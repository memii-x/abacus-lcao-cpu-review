# CPU 格点积分审查与复现

## 1. 最短复现路径

见[仓库首页](../../README.md)和 [tools/cpu_scf](../../tools/cpu_scf)。回归脚本固定使用 4 个 MPI 进程，逐一检查进程 0–3 的日志。每个进程的 OpenMP 线程数由 `OMP_NUM_THREADS` 指定，默认 2。脚本把 OpenBLAS 和 MKL 的线程数设为 1，保留外层网格并行。脚本不修改源算例，不接管作业调度。工作目录已存在时停止，以免混入旧结果。

四进程是复现脚本的设置。日常计算允许其他布局。三、六进程的 CO 例子都实际重分区并求力，分区单测覆盖 2 到 8 进程。并非所有输入都能从重分区获益。未测多节点性能。

本次使用 Ubuntu 22.04、GCC 11、CMake 3.22、Ninja、Open MPI 4.1.2、OpenBLAS、ScaLAPACK 2.1、FFTW 3.3 和 Libxc 5.1.7。CPU 支持 x86-64-v3 时可按如下方式对照。若处理器不支持，去掉两边的架构选项。构建脚本默认启用 LCAO、MPI、OpenMP、Libxc，关闭 ELPA、LibRI 和单元测试目标。

```bash
# 从本仓库根目录开始。另取完整基线，脚本在两个目录使用同一配置。
git worktree add --detach ../cpu-reference 985dd60a2881f8fd6b14379b3621e82253828e0d
opts=(-DCMAKE_C_FLAGS=-march=x86-64-v3 -DCMAKE_CXX_FLAGS=-march=x86-64-v3 -DLibxc_DIR=/usr/share/cmake/Libxc)
bash tools/cpu_scf/build.sh ../build-cpu "${opts[@]}"
cmake -S ../cpu-reference -B ../build-reference -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DENABLE_LCAO=ON -DENABLE_MPI=ON -DENABLE_OPENMP=ON -DENABLE_ELPA=OFF \
    -DENABLE_LIBRI=OFF -DENABLE_LIBXC=ON -DBUILD_TESTING=OFF "${opts[@]}"
cmake --build ../build-reference --parallel 4
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../results-cpu ../build-reference/abacus_basic_para
```

当前小算例的电子收敛阈值为 Si 10⁻⁸、CO 10⁻¹⁰。CO 在 10⁻⁸ 下关闭优化与基线之间也曾出现 1.39×10⁻⁶ eV/Å 的力差，故收紧自洽阈值，保留原有力误差上限。此设置仅用于小算例，不影响 32 原子基准。

结果分目录保留 `INPUT`、`STRU`、`KPT`、资源哈希、可执行文件哈希、`run.log` 和完整 `OUT.cpu`。独立基线可选。没有基线时以本程序的 `off` 对照。脚本在不收敛、数据缺失、能量差大于 10⁻⁷ eV、任一力分量差大于 10⁻⁶ eV/Å、关键路径未命中或额外矩阵与密度检查失败时退出非零。阈值仅用于这些小算例的回归检查。

## 2. 积分网格和 k 点如何分工

`ABACUS_CPU_SCF` 在进程启动时设定，所有进程取相同值，切换方式请重启程序。本次没有增加 INPUT 关键字。

| 值 | 原子覆盖 | 密度与势缓存 | 积分分区 | 其他 CPU 优化 |
|---|---|---|---|---|
| 未设或 off | 原始扫描 | 关闭 | 原 FFT 分区 | 关闭 |
| local | 提前退出、同类并行 | 请求 | 原 FFT 分区 | 关闭 |
| boxes | 同上 | 关闭 | 请求重分区 | 关闭 |
| on | 同上 | 请求 | 请求重分区 | 请求 |

**开关的含义**　`off` 关闭可选加速。LCAO 的 G² 分组、反向周期像的两个自旋指标转置、旋量轨道分布、分布式 LU 工作区、读档校验和静态极化修正始终生效。独立基线只修正球贝塞尔递推，因此 `off` 和 `base` 的源码及计时可以不同。对照须同时检查输出和路径。

- [入口](../../source/source_esolver/lcao_grid.h)在普通 LCAO KS 每次建新几何时规划，SCF、NSCF、MD、结构优化和独立的 `get_wf`、`get_pchg` 使用当前网格。对角化池按实际 `CPU_DIAG` 核实。LCAO 用户的 `kpar` 会在读入后另存，对角化分组和电荷 FFT 的归属分别判断。
- [积分分区](../../source/source_hamilt/module_gint/grid_boxes.h)按每块原子像轨道宽度平方估计工作量，依据分组人数切分，优先保留原有数据。CPU 使用未合并周期像的矩阵、FFT 分片与实际进程域相符、全员表决通过且估计峰值下降至少 15% 才重新分区。只改变局域积分工作归属。FFT 保留整个网格，势送到积分进程，密度、梯度和输出送回 FFT 进程。检查各进程 `CPU_GRID_BOX active`、`CPU_GRID_EXCHANGE` 和 `CPU_GRID_FORCE mapped`。自动分块不改变 FFT 尺寸，显式 bx、by、bz 优先。`CPU_GRID_TILES` 报告原块和选定块。估算成本在相对舍入误差内相同时保留当前块，空层修复仍优先。
- [局部缓存](../../source/source_hamilt/module_gint/scalar_grid.cpp)持有本次几何的轨道与索引，保留完整 R。密度用对角对称块及两倍非对角贡献，局域势按上三角与线程私有块归并。密度和势本身不跨调用缓存。当前收缩为双精度、矩阵布局相符、有轨道支撑、工作区可用才用缓存。进程内估算上限 512 MiB。未重分区时仍可命中。看 `CPU_GRID_CALL density=panels` 与 `potential=panels`。Gamma-only 已折叠晶格像，使用原算法。
- [密度矩阵变换](../../source/source_estate/module_dm/dmr_phases.h)在一次变换内按线程保存用到的有符号周期像相位。每个槽核对三个整数，碰撞时重算。单 k 请求只构造该列。按进程分配 8 MiB 预算，容量不足、单个原子对或有附加相位时使用直接计算。`CPU_DMR` 的 hits 和 misses 仅统计经过缓存的查询。
- [力](../../source/source_hamilt/module_gint/gint_fvl.cpp)保留独立的四点值和导数插值。力与应力同时请求时合并收缩。非局域实投影的批量力核只处理不带应力的非旋量力，其他组合仍计算完整力和应力。倒空间力借用当前结构因子前检查晶格、原子位置、单位谐波、整数 Miller 指标与 G。点积按各乘积绝对值之和估计末位舍入，非有限或不一致时直接算正弦余弦。检查 `CPU_GRID_FORCE shells`、`CPU_PROJECTORS`、`CPU_FORCE phases`。
- [其他算符](../../source/source_estate/module_charge/xc_grid_share.h)按本次输入挑选。PBE 点核核对泛函，梯度配对另查精度、网格和 G 与 −G 闭合。独立 XC 调用无需预存 Hartree 谱。FFT 共享转置要求一个节点和兼容的双精度电荷网格，首次正反各对照原生转置。分别查看 `CPU_XC`、`CPU_FFT_EXCHANGE`、`CPU_FFT executing=lines`、`CPU_TWO_CENTER`、`CPU_POSITION`。位置矩阵需单独请求 `out_mat_r`。
- [读写](../../source/source_estate/module_charge/chg_rhog_io.cpp)保留原记录顺序。二进制 NAO 波函数按带写，电荷按窗口汇集，复写同一文件会逐值核对 Miller 指标。复数载荷接收窗口至多 16 MiB。读取先校验全档，再交付本地分量。二进制不可用时沿用 cube 备选，找不到有效电荷时 `init_chg file` 报错，`auto` 可转原子初始化。旧的一通道档直接读到双通道时第一分量保留、第二分量补零。模拟非磁态的共线对照须准备自旋各半的双通道档。
- [静态极化](../../source/source_io/module_unk/berry_strings.h)沿用一阶位置矩，要求完整网格且每个自旋通道在所有 k 上的占据子空间维数相同。自旋间维数可不同，先乘同一横向串的两自旋行列式。四分量沿两个自旋分量展开同一空间算符。适配的短串才切到本地线性代数，内存、布局、串数或数值条件不合则集体回到分布式计算。单点串跨一个倒格矢。奇异或分数占据时不报告正常极化。查 `CPU_BERRY occupied` 和 `local_strings`。

### 已检查的范围

除首页的四进程标量计时外，开发过程中还做过共线、无 SOC 四分量、SOC+U、两种 U 入口、应力、ELF、dH、二进制波函数、实空间波函数及分波电荷的小样本检查。每项对应选定组合。旧式 U 加力或应力受基线输入约束。不能用这些样本推论全部排列。目标构建为 CPU、LP64、Libxc、无 LibRI。未引入不同的整数 ABI、独立实时传播算法或后续上游版本的所有修正。

| 检查 | 观察结果 |
|---|---|
| CO 四进程后处理 | 同档的 6 个波函数 cube 逐值一致，2 个分波电荷 cube 最大差约 10⁻¹⁷ |
| Si，8 个 k 点的二进制波函数 | 比较能级、占据和占据加权密度矩阵，后者最大差小于 10⁻¹⁴。简并带不要求逐列同相 |
| 非磁 Si 沿第三方向的电子相位 | 标量 4 带、共线 4+4 带和无 SOC 旋量 8 带，本地与分布式均打印 −0.03997。未用实际不等占据磁性材料验收 |
| CO 两个移动几何 | 每步四进程重新分配积分，运行日志的力分量最大差 6×10⁻¹⁰ eV/Å |
| 非共线 Fe | 末力去均值前合力在 10⁻⁸ 阈值下曾差约 2.41×10⁻⁶ eV/Å，收紧至 10⁻¹⁰ 后两次短测均低于 4×10⁻⁹ eV/Å。无单项归因 |

### 逐模块审查

[按模块拆开的分支](https://github.com/memii-x/abacus-lcao-cpu-review/commits/review/cpu-by-module)以 `985dd60` 为基线。各模块首次差异和后续修正分列，链接指向独立提交。跨模块接口按下表归组，单个中间提交可能依赖后续文件。请以完整分支编译和运行。主分支保留原开发历史。

| 主题 | 差异 |
|---|---|
| 公共开关与高阶球贝塞尔回归 | [ff250991](https://github.com/memii-x/abacus-lcao-cpu-review/commit/ff25099120f1d4e7234b0fafe6140e2f19b5c951) |
| 变长 MPI 收集 | [b65f205e](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b65f205e67540674056e5b3772ac32611afa3a7b) |
| 分布式 LU 主元和空列 | [77399512](https://github.com/memii-x/abacus-lcao-cpu-review/commit/77399512d5f0df49955a72dccee67c0af4222df9) |
| FFT 线分批 | [deb4fa6e](https://github.com/memii-x/abacus-lcao-cpu-review/commit/deb4fa6e928bbcacc9ada2259c1529d9626ff070) |
| 节点内 FFT 交换与调用期 | [f1581405](https://github.com/memii-x/abacus-lcao-cpu-review/commit/f1581405771dc7473ffdc3e35a9eb0888b4cb778) |
| 倒空间壳层、分块 | [ebcf38a4](https://github.com/memii-x/abacus-lcao-cpu-review/commit/ebcf38a4c94e923c7a2d3a1138c5ff19bbcfe787) |
| 原子与芯电荷径向表 | [c5a46790](https://github.com/memii-x/abacus-lcao-cpu-review/commit/c5a46790edaff998f81530b933d2e44f8c05479b) |
| 二进制电荷读写 | [2a663651](https://github.com/memii-x/abacus-lcao-cpu-review/commit/2a6636516faa9fafd7e6b9289ad4a602119d74bd) |
| SCF 外推历史与变胞入口 | [9c5d692b](https://github.com/memii-x/abacus-lcao-cpu-review/commit/9c5d692b91c6f4ca076f462a33a868e193e8c281) |
| 有序邻接表 | [74265c9d](https://github.com/memii-x/abacus-lcao-cpu-review/commit/74265c9d2f2d4b07278c8c7ebe0d47c076c48c05) |
| 轨道分布描述符 | [7f40d101](https://github.com/memii-x/abacus-lcao-cpu-review/commit/7f40d1014ae3457636b327c14f17a129c1f6c214) |
| 双中心积分 | [0b6105da](https://github.com/memii-x/abacus-lcao-cpu-review/commit/0b6105daad63e1fe72a2bffee281b288f9531d63) |
| 位置矩阵与角函数复用 | [8d2082a8](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8d2082a8a7f3acdbb30e60f28020c080be2138d3) |
| 非局域投影和导数 | [9ea57d24](https://github.com/memii-x/abacus-lcao-cpu-review/commit/9ea57d247d7fed6dfdeba6c65fad27dd4c0c674a) |
| 积分分区与 MPI 交换 | [4178e176](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4178e176813a820f4112b7c375fa1a8bb0bb8f5a) |
| 局域矩阵与几何缓存 | [99005d97](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81) |
| 自旋块、输出读者与格点力 | [d7f3b8c5](https://github.com/memii-x/abacus-lcao-cpu-review/commit/d7f3b8c5841ff153f95572aa0d90f041747820d0) |
| KS 和后处理入口 | [8ac512fb](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8ac512fbad5cdc69694264124ae5f547e2b2b995) |
| 密度矩阵变换 | [0ca5ba2c](https://github.com/memii-x/abacus-lcao-cpu-review/commit/0ca5ba2c1c3ad081ab515a97cfd9f5eb7e9c11af) |
| Hartree 谱与梯度 | [e8d2c30d](https://github.com/memii-x/abacus-lcao-cpu-review/commit/e8d2c30de4c3bfc01067a67a952f30070c8164ab) |
| 交换关联点核和非共线梯度 | [49488c74](https://github.com/memii-x/abacus-lcao-cpu-review/commit/49488c741e22e2988b8bdb284fae162c2c70428a) |
| 倒空间力 | [00f80e26](https://github.com/memii-x/abacus-lcao-cpu-review/commit/00f80e26c25da1b8280698d48b22ccb5cf0b8b12) |
| 整带二进制波函数 | [19c1cd36](https://github.com/memii-x/abacus-lcao-cpu-review/commit/19c1cd3624c2fab14f80c5714686d931b804cc18) |
| 分块成本平局修正 | [92cb98d2](https://github.com/memii-x/abacus-lcao-cpu-review/commit/92cb98d2b14098ce684a1c84511ab4912c6da2b8) |
| 密度矩阵按需计算周期像相位 | [a4c0f371](https://github.com/memii-x/abacus-lcao-cpu-review/commit/a4c0f3714705777a6c6c30ea8c70e221959d4723) |
| 倒空间力相位校验及分块、相位边界单测 | [b61da10e](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b61da10ec9a219ba43c4d0a6dc52de880b15da1b) |
| 静态 Berry 极化 | [7383c423](https://github.com/memii-x/abacus-lcao-cpu-review/commit/7383c42306dea7544e56c4f01d09c6736c5b8ec6) |

## 3. 历史小算例对照

下表和时间记录来自修正高阶球贝塞尔递推之前的两份程序。它们共享同一处数值问题，彼此吻合只说明两条路径一致。重新对照请使用上方带相同修正的基线，当前 32 原子数据见[首页](../../README.md)。

程序源码提交 `2160f0bf3`，完整基线 `c10318040`。四个 MPI 进程，每进程两个线程。脚本以仓内 [Si 输入](../../tests/03_NAO_multik/scf_pp_upf1) 的 STRU、KPT 和资源为起点，生成用于对照的多 k 自洽输入。CO 是脚本构造的偏心双原子真空算例，使用仓内赝势和轨道。两例均为普通 LCAO SCF，25 Ry、scf_thr 10⁻⁸、ScaLAPACK、计算力，symmetry 为 −1。

| 算例 | 实际行为 | on 对未改动基线的能量差 eV | 最大力差 eV/Å |
|---|---|---:|---:|
| Si，8 k，kpar 2 | 每池 4 k，保留原 FFT 分区，命中轨道缓存 | 8.53×10⁻¹⁴ | 输出精度内为 0 |
| CO，2 k，kpar 1 | 4 个积分区全部启用，重分区前有 2 个空进程 | 1.14×10⁻¹³ | 输出精度内为 0 |
| CO，仅将 kpar 改成 2 | 每池 1 k，重分区与求力同时命中 | 1.14×10⁻¹³ | 1×10⁻¹⁰ |
| CO，kpar 2，增加密度与矩阵输出 | 额外核对位置表与输出值 | 1.36×10⁻¹² | 1×10⁻¹⁰ |

主测试中 CO 的估算峰值从 846690 降到 346281。四进程各有 29 次势导入和 28 次密度导出。扩展测试比较 373248 个密度值，打印值最大差 3×10⁻¹³。H(R)、S(R)、r(R) 文本数值最大差分别为 2×10⁻¹²、0、6.99×10⁻¹⁷。另以 Open MPI 多程序方式让一个进程关闭、三个进程请求 boxes，确认全组保留原布局且收敛。

同一轮 Si 的 cal_gint_vl 与 cal_gint_rho 合计约 0.25→0.20 秒，CO 约 0.13→0.08 秒。ESolver_KS.runner 分别约 0.35→0.29 秒和 0.75→0.84 秒。单次小算例的计时受调度、初始化和通信影响，CO 的整个求解阶段反而较慢。网格计时不含全部外部交换，不能外推实际生产收益。

以上历史测试仅覆盖当时的标量 CPU 版本。当前分支的自旋、应力和读档覆盖情况见第 2 节。未验证 GPU、多节点、其他 BLAS 或生产规模。
