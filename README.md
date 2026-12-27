# ABACUS LCAO 公共模块的 CPU 优化

本仓库基于 ABACUS `develop` 的 `ebc799131`，整理实空间格点积分、对角化、FFT 和矩阵运算等 CPU 优化。改动源于实时 TDDFT 计算，以下用常规 LCAO 自洽计算（SCF）评估。

[编译与测试](#测试方法) · [按模块查看提交](docs/developers_guide/cpu_scf.md#逐模块审查) · [评审建议](docs/developers_guide/cpu_optimization_review.md)

<a id="用自己的算例"></a>

## 启用方式

可选优化默认关闭。在启动 MPI 前设置以下环境变量，原有 `INPUT` 可以沿用。

```bash
export ABACUS_CPU_SCF=on
```

## ScaLAPACK 对角化

原程序每轮自洽都重新创建求解器，丢失了上轮的扩容记录。现在 `scalapack_gvx` 按 k 点记录所需的额外空间，每轮仍求解当前矩阵。

**64 原子 Si₅₆Ge₈ 整次用时从 7.11 秒降至 5.45 秒，减少 23.4%。** 两版均用 14 轮收敛。Γ 点从每轮重试变为仅首轮重试，实际求解从 28 次降至 15 次。另一个 k 点仍求解 14 次。

两版均沿用原积分分工。上述结果取两对交换运行顺序的平均值。原本无需重试的算例没有这部分收益。

[代码改动](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b8374211ae10f2a8281ec0e76d450a4fb94c3d36) · [数值核对与复现](tools/cpu_scf/grid_balance/solver.md)

<a id="建议先看格点积分"></a>

## 实空间格点积分

- **轨道值复用**　原子位置和网格不变时，各轮自洽可复用格点上的轨道值。电子密度和局域势仍逐轮更新。
- **MPI 负载均衡**　程序比较各进程的积分工作量、矩阵转换和数据交换开销，再决定是否重新分配积分。FFT 分区保持不变。

### 单独评估 MPI 负载均衡

使用对角化修复前的同一程序，其他优化保持开启。箭头从固定原分工指向自动选择，取两对平均用时。

| 三维算例 | 自动选择 | 格点段（秒） | 整次（秒） |
|---|---|---:|---:|
| 分层硅锗 Si₃₂Ge₁₆ | 重新分配 | 1.62 → 1.20 | 6.36 → 5.91 |
| 角区掺锗 Si₅₆Ge₈ | 保留原分工 | 1.03 → 1.04 | 7.08 → 7.27 |

分层硅锗的格点段用时减少 25.7%，整次减少 7.2%。角区掺锗最初慢了 0.19 秒，[复测十对](tools/cpu_scf/grid_balance/README.md#doped-solver)有快有慢，按运行波动记录。

格点段取各进程累计用时的最大值，含矩阵转换与通信。整次从 MPI 启动计至退出，包含求力和输出。

[单独测试负载均衡](tools/cpu_scf/grid_balance/README.md) · [分区判据与日志](docs/developers_guide/cpu_scf.md#积分分区与进程间通信)

<a id="普通-scf-实测"></a>
<a id="分项比较"></a>

## 常规 SCF 性能对照

以下为 32 原子算例的[历史对照](tools/cpu_scf/bench32/README.md#参考数据)（`985dd60` → `7529b9e`），包含多项 CPU 优化，早于上述对角化修复。两例均用 4 个 MPI 进程，每进程 2 个线程，`kpar=2`。

| 算例 | 进程 0 格点用时（秒） | 格点加速比 | 整次用时（秒） | 整体加速比 |
|---|---:|---:|---:|---:|
| 体相硅 | 5.97 → 4.97 | 1.20× | 12.14 → 10.92 | 1.11× |
| 单层硅烯 | 6.23 → 2.69 | 2.31× | 17.99 → 13.76 | 1.31× |

格点用时取自进程 0，不能代表其他进程。两例均计算力并写出电荷，只有单层硅烯重新分配了积分。

<details>
<summary>后续分配策略复测与补充算例</summary>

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

</details>

<a id="两组-scf-算例的覆盖范围"></a>

<details>
<summary>查看原始 24 个主题在两例中的执行情况</summary>

下表对应原两轮对照（优化版 `7529b9e`）。[更新后的分区记录](tools/cpu_scf/bench32/README.md#分界层与空块)单独列出。

24 个审阅主题包含性能优化、公共接口和数值修正。不同计算任务调用的模块不同，单次 SCF 仅覆盖其中一部分。

- **两例均执行的优化**包括轨道值复用、分批 FFT、节点内 FFT 转置、标量密度梯度配对、非局域投影和倒空间力相位复用。只有单层硅烯实际调整了积分分区。表中未单独测量各项 FFT 优化的加速比。
- **其他计算类型**涉及不同的优化。例如，`nspin=4` 计算涉及旋量分布，非共线磁化梯度还可采用配对 FFT。静态 Berry 相位极化需单独进行 NSCF 计算并启用 `berry_phase`。跨离子步的缓存复用则需在结构优化或分子动力学等多步计算中评估。
- **可选输出**中，`out_mat_r` 控制位置矩阵输出，`out_wfc_lcao` 控制 LCAO 波函数输出。位置算符建表还用于实时 TDDFT。采用混合规范（`td_stype=2`）或设置 `out_current=2` 时，程序会在[初始化阶段](source/source_lcao/module_rt/td_info.cpp)建立位置算符积分表，无需额外输出位置矩阵。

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

- [对角化修复](tools/cpu_scf/grid_balance/solver.md#用同一个算例复现)　固定输入和优化开关，分别构建修复前、后两个版本。
- [MPI 负载均衡](tools/cpu_scf/grid_balance/README.md#直接运行)　只编译一次，切换 `ABACUS_CPU_GRID_BALANCE=off/auto`。
- [32 原子综合对照](tools/cpu_scf/bench32/README.md#运行)　在装好依赖的 Linux 单节点执行以下命令。

```bash
git clone https://github.com/memii-x/abacus-lcao-cpu-review.git
cd abacus-lcao-cpu-review
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
cat ../cpu32/results/summary.md
```

[Si 和 CO 小算例](docs/developers_guide/cpu_scf.md#快速编译与小算例验证) · [分项计时](tools/cpu_scf/bench32/README.md#各项用时) · [运行日志](docs/developers_guide/cpu_scf.md#优化选项与运行日志)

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
