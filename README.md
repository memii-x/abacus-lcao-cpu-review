# ABACUS LCAO 公共模块的 CPU 优化

本仓库整理了 ABACUS LCAO 公共模块的 CPU 优化，主要涉及实空间格点积分、FFT、矩阵运算和文件读写。

这些优化最初针对原子数较少、k 点采样较密的实时 TDDFT 计算。仓库按模块列出代码差异，并提供常规 SCF 对照算例，便于开发者核对数值结果、比较计算耗时，评估哪些改动适合合入 ABACUS 主线。

代码基于 ABACUS `develop` 分支的 `ebc799131`。[main 分支](https://github.com/memii-x/abacus-lcao-cpu-review)提供完整的可编译工程。[审阅分支](https://github.com/memii-x/abacus-lcao-cpu-review/commits/review/cpu-by-module)按 24 个主题整理原始改动和后续修正，相关提交见[模块索引](docs/developers_guide/cpu_scf.md#逐模块审查)。

[对角化实测](tools/cpu_scf/grid_balance/solver.md) · [单独测试负载均衡](tools/cpu_scf/grid_balance/README.md) · [按模块查看改动和评审建议](docs/developers_guide/cpu_optimization_review.md) · [编译与常规 SCF 测试](#测试方法)

<a id="用自己的算例"></a>

## 启用方式

可选优化默认关闭。使用现有算例时无需修改 `INPUT`，在提交脚本中启动 MPI 前设置以下环境变量即可。

```bash
export ABACUS_CPU_SCF=on
```

## ScaLAPACK 对角化

一轮自洽中，如果某个 k 点的重正交工作区不足，求解器会扩容再算。现在它会在扩容成功后记住这个 k 点需要的额外空间，供后续迭代使用。每轮仍然求解新的矩阵。

实验室单机测试采用 64 原子的角区掺锗硅，4 个 MPI 进程，每进程 2 个线程，`kpar=2`。修复前后都开启 CPU 优化并沿用原积分分工。两版都经 14 轮自洽收敛，完成求力和电荷输出。

| 比较项 | 修复前 | 修复后 |
|---|---:|---:|
| Γ 点实际求解次数 | 28 | 15 |
| 另一个 k 点实际求解次数 | 14 | 14 |
| 整次平均用时 | 7.112 秒 | 5.451 秒 |

**整次用时减少 23.36%，加速比为 1.305×。** 用时取两对正反序测试的平均值。次数来自另行观测，按每个 k 点的集体求解计数。这个算例原来每轮都需要重试，其他算例的收益取决于是否出现同类重试。

[求解器改动](https://github.com/memii-x/abacus-lcao-cpu-review/commit/30c1ed7f3dc6a577a7e4a5d1053732c10718f0de) · [逐次计时、数值与复现方法](tools/cpu_scf/grid_balance/solver.md)

<a id="建议先看格点积分"></a>

## 实空间格点积分

### [轨道值复用](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81)（`local`）

当原子位置和积分网格保持不变时，程序缓存原子轨道在格点上的取值，供后续自洽迭代中的密度重建和局域势积分复用。电子密度和局域势仍逐轮更新。

### 单独评估 MPI 负载均衡

原来每个进程在自己负责的 FFT 网格上做积分。一个进程如果分到很多轨道重叠的区域，就可能让其他进程等它。让空闲进程分担积分能减少等待，也可能增加矩阵副本和数据传输。程序会比较这些成本，预计有净收益才调整分工。FFT 仍计算完整网格。

**下面单独比较积分分工，使用对角化修复前的版本。** 两边使用同一个程序，其他可选优化都保持开启。箭头左边沿用原来的分工，右边由程序决定是否重新分配。

| 三维算例 | 程序的决定 | 格点段用时（秒） | 整次用时（秒） |
|---|---|---:|---:|
| 分层硅锗 Si₃₂Ge₁₆ | 重新分配 | 1.615 → 1.200 | 6.362 → 5.906 |
| 角区掺锗 Si₅₆Ge₈ | 保留原分工 | 1.025 → 1.040 | 7.080 → 7.269 |

分层硅锗两次都重新分配，格点段平均少用 25.70%，整次少用 7.16%。角区掺锗保留原分工，最初两对整次平均多用 2.68%。随后[同条件复测十对](tools/cpu_scf/grid_balance/README.md#doped-solver)，自动选择 7 次快、3 次慢，平均少用 0.52%。原来的变慢没有稳定重现，按运行波动记录。

时间为两次平均，第二次调换运行顺序。格点段计入密度重建、局域势积分及其矩阵转换和通信，在所有进程中取累计时间最长的一个。整次用时从启动 MPI 到程序退出，包含选择分区、对角化、求力和输出。

[算例、逐次用时与复现命令](tools/cpu_scf/grid_balance/README.md) · [分项代码提交](docs/developers_guide/cpu_optimization_review.md#格点优化的分项提交) · [为什么会多花时间](docs/developers_guide/cpu_optimization_review.md#为什么负载均衡要单独测)

### 在自己的算例上比较

两次都设置 `ABACUS_CPU_SCF=on`，只改 `ABACUS_CPU_GRID_BALANCE`。设为 `off` 时沿用原分工，设为 `auto` 或不设置时由程序选择。自动模式下，在日志中查找 `CPU_GRID_BOX`，`active=1` 表示确实重新分配了积分，`active=0` 表示保留原分工。[分区方法与日志](docs/developers_guide/cpu_scf.md#积分分区与进程间通信)

<a id="普通-scf-实测"></a>
<a id="分项比较"></a>

## 常规 SCF 性能对照

**以下是 32 原子算例的历史记录，用于比较多项优化的综合效果。** [上面的单项测试](tools/cpu_scf/grid_balance/README.md)另用两组三维算例。

**测试对象为非自旋极化的单点 SCF（`calculation scf`、`nspin=1`）。** 两个算例均从原子电荷开始自洽，收敛后计算原子力并写出电荷存档。未计算应力、静态极化或实时响应，未输出位置矩阵和波函数。

下表保留[基线版 `985dd60` 与优化版 `7529b9e` 的两轮平均用时](tools/cpu_scf/bench32/README.md#参考数据)，测试在 WSL 环境中完成。两版均使用 4 个 MPI 进程，每进程 2 个 OpenMP 线程，`kpar=2`。箭头两侧依次为基线版和优化版（`on`）的用时。

| 32 原子算例 | 进程 0 格点用时 | 进程 0 格点加速比 | 整次用时 | 整体加速 |
|---|---:|---:|---:|---:|
| 体相硅 | 5.970 → 4.965 秒 | 1.20× | 12.144 → 10.923 秒 | 1.11× |
| 单层硅烯 | 6.225 → 2.690 秒 | 2.31× | 17.991 → 13.760 秒 | 1.31× |

**计时范围**　格点积分用时取自 MPI 进程 0 的日志，为该进程密度重建和局域势积分的累计用时。重新分区会改变各进程承担的工作量，单个进程的计时不能代表整个并行阶段。整体加速比按 MPI 启动至进程退出的墙时计算，包含初始化、对角化、求力和文件读写。

单层硅烯的整体加速比 1.31× 反映多项优化的综合效果。两版采用相同的对角化算法，体相硅均经 13 轮自洽收敛，单层硅烯均为 19 轮。

### 更新计算任务分配策略后的复测

该次调整了 MPI 积分分区的代价估算、本地一维 FFT 的批宽、倒空间力的相位复用条件和芯电荷力的线程数。下表比较[调整前](https://github.com/memii-x/abacus-lcao-cpu-review/tree/2a79f01d006ec5c41a477728bf5b429e67fd850f)与[调整后](https://github.com/memii-x/abacus-lcao-cpu-review/tree/ffbcfbea086bf33e656a2cfa5d4d9dbec82e803f)的两个版本，均设置 `ABACUS_CPU_SCF=on`，沿用上述输入与并行配置，每版每例各运行一次。

| 32 原子算例 | 进程 0 格点用时（秒） | 整次用时（秒） | 自洽轮数 |
|---|---:|---:|---:|
| 体相硅 | 5.06 → 5.02 | 11.133 → 11.057 | 13 |
| 单层硅烯 | 2.77 → 2.87 | 14.235 → 14.520 | 19 |

两版在这两个算例中选择了相同的积分分区和 FFT 批宽，计算倒空间力时均复用了相位。所用赝势没有非线性芯电荷修正。单次用时有升有降，无法据此判定四项改动的稳定收益。[逐项核对与数值误差](tools/cpu_scf/bench32/README.md#计算任务分配策略复测)

### 积分负载分布与算例代表性

二维材料沿 z 方向设置真空层时，若 FFT 网格也沿 z 方向分片，部分进程可能只覆盖真空区域。此时各进程分得的网格点数相近，实际承担的积分工作量却可能相差很大。若减少的等待时间足以抵消额外的数据交换开销，重分区就有望缩短计算时间。

原单层硅烯算例中，两种判据均触发了重分区。为比较判据的差异，补充测试将硅烯层沿 z 方向整体平移，并改用 2 个 MPI 进程、每进程 4 个线程。在这一配置下，仅新版触发重分区，两轮平均墙时缩短 3.11%。实际收益还取决于层在晶胞中的位置、轨道分布及并行布局。现有算例不足以估计二维材料的典型提速幅度。

[偏移硅烯与金刚石的补充对照](tools/cpu_scf/bench32/README.md#分配策略的补充对照) · [逐进程计时](tools/cpu_scf/bench32/README.md#偏移硅烯的逐进程计时)

## 两组 SCF 算例的覆盖范围

下表对应原两轮对照（优化版 `7529b9e`）。[更新后的分区记录](tools/cpu_scf/bench32/README.md#分界层与空块)单独列出。

24 个审阅主题包含性能优化、公共接口和数值修正。不同计算任务调用的模块不同，单次 SCF 仅覆盖其中一部分。

- **两例均执行的优化**包括轨道值复用、分批 FFT、节点内 FFT 转置、标量密度梯度配对、非局域投影和倒空间力相位复用。只有单层硅烯实际调整了积分分区。表中未单独测量各项 FFT 优化的加速比。
- **其他计算类型**涉及不同的优化。例如，`nspin=4` 计算涉及旋量分布，非共线磁化梯度还可采用配对 FFT。静态 Berry 相位极化需单独进行 NSCF 计算并启用 `berry_phase`。跨离子步的缓存复用则需在结构优化或分子动力学等多步计算中评估。
- **可选输出**中，`out_mat_r` 控制位置矩阵输出，`out_wfc_lcao` 控制 LCAO 波函数输出。位置算符建表还用于实时 TDDFT。采用混合规范（`td_stype=2`）或设置 `out_current=2` 时，程序会在[初始化阶段](source/source_lcao/module_rt/td_info.cpp)建立位置算符积分表，无需额外输出位置矩阵。

<details>
<summary>展开查看 24 个主题在体相硅和单层硅烯中的执行情况</summary>

下表按[模块索引](docs/developers_guide/cpu_scf.md#逐模块审查)的顺序，依据 `7529b9e` 两轮 `on` 模式的输入、运行日志和相应的代码调用关系整理。各主题可能包含多条计算路径，表中仅列出本次实际涉及的部分。

| 序号 | 改动主题 | 体相硅 | 单层硅烯 | 说明 |
|---:|---|---|---|---|
| 1 | 格点轨道值复用 | 4 个进程 | 4 个进程 | 密度重建和局域势积分均使用缓存 |
| 2 | 积分分区与 MPI 交换 | 保留原分区 | 重新分区 | 两例均评估负载，仅硅烯执行跨分区数据交换 |
| 3 | 倒空间分组与积分分块 | 保留 5×3×3 | 5×5×3 → 4×4×5 | 两例均按 G² 分组，积分块尺寸由程序选择 |
| 4 | 自旋分量与格点求力 | 标量求力 | 标量求力 | 使用径向壳层计算轨道梯度，未计算应力或旋量贡献 |
| 5 | KS 计算与后处理网格 | SCF | SCF | 未运行实空间波函数或分波电荷后处理 |
| 6 | 密度矩阵变换 | 已复用相位 | 已复用相位 | 各线程按需缓存周期像相位 |
| 7 | 分批 FFT | 已执行 | 已执行 | 多条一维 FFT 分批计算 |
| 8 | 节点内 FFT 通信 | 已执行 | 已执行 | 正反向转置均使用共享内存 |
| 9 | Hartree 势与密度梯度 | 已复用频谱 | 已复用频谱 | 梯度计算复用已有的电荷密度频谱 |
| 10 | 交换关联与梯度变换 | 标量 PBE | 标量 PBE | 执行 PBE 逐点融合和标量梯度配对，未涉及非共线磁化梯度 |
| 11 | 双中心积分 | 已执行 | 已执行 | 复用径向插值并筛选非零角动量耦合项 |
| 12 | 位置矩阵建表 | 未涉及 | 未涉及 | `out_mat_r=0`，未请求位置矩阵输出 |
| 13 | 非局域投影及导数 | 已执行 | 已执行 | 势矩阵和原子力均采用批量投影计算 |
| 14 | 倒空间力 | 已复用相位 | 已复用相位 | 使用当前结构因子中的相位 |
| 15 | 电荷径向表 | 建表，未复用 | 建表，未复用 | 原子电荷和 SCC 力的径向表均记录为 `hit=0` |
| 16 | 离子步电荷外推 | 跳过初始化 | 跳过初始化 | 单点 SCF 无需为下一离子步分配外推历史 |
| 17 | 原子邻接表 | 已执行 | 已执行 | 两例均构建有序邻接表 |
| 18 | 并行轨道分布 | 标量布局 | 标量布局 | 使用公共布局初始化，未涉及旋量分量配对 |
| 19 | 变长 MPI 收集 | 已执行 | 已执行 | 用于第 21 项电荷写出，属于同一写出过程 |
| 20 | 分布式 LU 主元与空列处理 | 未涉及 | 未涉及 | 本项调整的 TD 调用点未执行 |
| 21 | 二进制电荷读写 | 仅写出 | 仅写出 | 从原子电荷初始化，未读取旧存档或复用已有 Miller 索引 |
| 22 | 整带波函数写出 | 未涉及 | 未涉及 | `out_wfc_lcao=0` |
| 23 | 静态 Berry 相位 | 未涉及 | 未涉及 | `berry_phase=0`，未进行[极化所需的 NSCF 计算](source/source_io/module_parameter/read_inp_postproc.cpp) |
| 24 | 优化开关与回归测试 | 读取开关 | 读取开关 | 两版均含球贝塞尔递推修正，单元测试不计入 SCF 用时 |

可在各轮的 `run.log` 中核对执行记录。例如，`CPU_GRID_BOX` 的 `active` 表示是否重分区，`CPU_RADIAL` 的 `hit` 表示是否复用径向表。详见[日志标识](docs/developers_guide/cpu_scf.md#优化选项与运行日志)及[分项计时](tools/cpu_scf/bench32/README.md#各项用时)。

</details>

<a id="复现-32-原子体相与二维材料的计时"></a>
<a id="快速编译与小算例验证"></a>

## 测试方法

**只测负载均衡**时，按[三维算例说明](tools/cpu_scf/grid_balance/README.md#直接运行)编译当前版本一次即可。以下命令用于比较 32 原子算例的多项优化。

在已安装[编译依赖](tools/cpu_scf/bench32/README.md#运行)的 Linux 单节点上执行以下命令。脚本从 Git 历史中提取[基线版](https://github.com/memii-x/abacus-lcao-cpu-review/commit/985dd60a2881f8fd6b14379b3621e82253828e0d)，在新目录 `../cpu32` 中分别编译两个版本，核对总能、力和电荷。

```bash
git clone https://github.com/memii-x/abacus-lcao-cpu-review.git
cd abacus-lcao-cpu-review
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
cat ../cpu32/results/summary.md
```

测试脚本采用固定的并行布局，便于复现。实际计算可根据体系规模和硬件配置调整进程数与线程数。小规模验证可使用 [Si 和 CO 算例](docs/developers_guide/cpu_scf.md#快速编译与小算例验证)。

[分项计时](tools/cpu_scf/bench32/README.md#各项用时) · [原 20 次运行记录](tools/cpu_scf/bench32/measured.csv) · [本次 4 次复测记录](tools/cpu_scf/bench32/workload.csv) · [运行日志说明](docs/developers_guide/cpu_scf.md#优化选项与运行日志)

---

<p align="center">
    <img src="docs/abacus-logo.svg">
</p>

<p align="center">
    <a href="https://github.com/deepmodeling/abacus-develop/actions/workflows/test.yml">
        <img src="https://github.com/deepmodeling/abacus-develop/actions/workflows/test.yml/badge.svg">
    </a>
</p>

<a id="readme-top"></a>

# About ABACUS

ABACUS (**A**tomic-orbital **B**ased **A**b-initio **C**omputation at **US**tc) is an open-source package based on density functional theory (DFT). The package utilizes both plane wave and numerical atomic basis sets with the usage of pseudopotentials to describe the interactions between nuclear ions and valence electrons. ABACUS supports LDA, GGA, meta-GGA, and hybrid functionals. Apart from single-point calculations, the package allows geometry optimizations and ab-initio molecular dynamics with various ensembles. The package also provides a variety of advanced functionalities for simulating materials, including the DFT+U, VdW corrections, and implicit solvation model, etc. In addition, ABACUS strives to provide a general infrastructure to facilitate the developments and applications of novel machine-learning-assisted DFT methods (DeePKS, DP-GEN, DeepH, DeePTB etc.) in molecular and material simulations.

# Online Documentation
For detailed documentation, please refer to [our documentation website](https://abacus.deepmodeling.com/).

See our [Github Pages](https://mcresearch.github.io/abacus-user-guide/) for more tutorials and developer guides.
