# LCAO 公共模块改了哪些地方？

[首页的硅和硅烯对照](../../README.md#普通-scf-实测) · [按模块查提交](#逐模块审查) · [跑小算例](#快速编译与小算例验证) · [复现计时](../../tools/cpu_scf/bench32/README.md)

格点积分的两处改动可以分开看。`local` 让每个进程少做重复计算，`boxes` 让进程之间分工更均匀。体相硅只用上了前一项，单层硅烯两项都用上了。

## 哪些量可以复用？

同一套原子轨道在同一个格点上的取值，只要结构和网格没变，就可以重复使用。密度矩阵和局域势会随自洽迭代改变，每轮仍然要用最新的值。

[局部矩阵计算](../../source/source_hamilt/module_gint/scalar_grid.cpp)把每个网格块上的轨道值和索引保存下来。重建密度时利用对称性，只算一次非对角块的贡献，再乘以二。计算局域势矩阵时，各线程先算上三角块，最后合并结果。两项计算都保留了轨道所属的周期像。

程序会检查这次运算的精度和矩阵布局。只有双精度、布局匹配、块内有轨道且工作区够用时才使用缓存。缓存按每个进程 512 MiB 的上限估算。Gamma-only 的矩阵已经合并了周期像，仍用原来的算法。

<a id="2-积分网格和-k-点如何分工"></a>

## 为什么不直接把网格均分？

在[单层硅烯](../../tools/cpu_scf/bench32/sheet32)里，四个进程都要参与 FFT，但其中两个进程分到的区域全是真空。算轨道积分时，只有另外两个进程需要做计算。

程序保留 FFT 的分区，另外为积分分工。分区在准备网格时确定，每轮自洽按这一分工交换数据。

1. [估算工作量](../../source/source_hamilt/module_gint/grid_boxes.h)。局部矩阵乘法的规模取决于轨道对的数量。程序先数出每块网格上有多少轨道（包括周期像），再把这个数平方，作为该块的工作量估计。
2. [决定是否调整分区](../../source/source_hamilt/module_gint/gint_info.cpp)。先检查 FFT 分区和实际进程布局。所有进程都能参加，且预计最忙的进程至少减少 15% 的积分工作量，才考虑重新分配。这个百分比是工作量估算，实际省时还取决于通信开销。
3. [交换数据](../../source/source_hamilt/module_gint/divide_info.cpp)。FFT 进程把局域势送到负责相应区域积分的进程。算完后，密度、梯度和要输出的网格数据按原来的 FFT 分区送回。

体相硅在四个进程上的负载本来就接近，程序保留了原分区。四个进程仍然可以各自复用轨道值。

`kpar` 决定 LCAO 对角化如何分配 k 点。[网格初始化](../../source/source_esolver/lcao_grid.h)单独检查各进程实际持有的电荷网格。SCF、NSCF、MD 和结构优化每次建立新结构时都会重新判断，`get_wf` 和 `get_pchg` 则用各自的输出网格。

## 怎样看出程序用了哪项优化？

在启动 MPI 前为所有进程设置相同的 `ABACUS_CPU_SCF`。换一种设置时重新启动程序，`INPUT` 不用改。

| 设置 | 复用轨道值 | 重新分配积分 | 其他可选优化 |
|---|---|---|---|
| 未设置或 `off` | 关 | 关 | 关 |
| `local` | 开 | 关 | 关 |
| `boxes` | 关 | 开 | 关 |
| `on` | 开 | 开 | 开 |

表中的“开”表示程序会检查能否使用。后三种设置还共用一项改动，在判断原子覆盖哪些网格块时，程序按原子种类并行处理，能提前确定结果就结束扫描。

例如，按[首页命令](../../README.md#复现-32-原子体相与二维材料的计时)跑完后，可以比较两个算例第一轮的日志。

```bash
grep -hE 'CPU_GRID_BOX |CPU_GRID_CALL |CPU_GRID balance=' ../cpu32/results/r1/si32/on/run.log | head
grep -hE 'CPU_GRID_BOX |CPU_GRID_CALL |CPU_GRID balance=' ../cpu32/results/r1/sheet32/on/run.log | head
```

| 想确认什么 | 在日志里找什么 |
|---|---|
| 积分任务有没有重新分配 | `CPU_GRID_BOX` 中的 `active=1` 表示已调整。`insufficient_gain` 表示预计收益太小，保留原分区。 |
| 有没有复用轨道值 | `CPU_GRID_CALL density=panels` 和 `CPU_GRID_CALL potential=panels` 分别对应密度重建和局域势积分。 |
| 数据有没有按新分区交换 | `CPU_GRID_EXCHANGE` 记录势和密度的交换次数，`CPU_GRID_FORCE mapped=1` 表示求力也使用了新分区。 |
| 网格块大小有没有改变 | `CPU_GRID_TILES` 列出调整前后的块大小。合法的 `bx`、`by`、`bz` 输入优先，FFT 网格尺寸保持不变。 |
| 对角化如何分组 | `CPU_DIAG` 列出进程所在的 k 点组和分到的 k 点数。 |

## 逐模块审查

下面按用途列了 24 项改动，既有减少计算量的优化，也有分布式数组、读档和数值计算方面的修正。

[审阅分支](https://github.com/memii-x/abacus-lcao-cpu-review/commits/review/cpu-by-module)从 [`985dd60`](https://github.com/memii-x/abacus-lcao-cpu-review/commit/985dd60a2881f8fd6b14379b3621e82253828e0d) 开始按模块拆分。点击提交可以看对应的代码差异。同一行里还列出了相关的后续修正。部分接口由多个模块共用，编译时请用 `main` 的完整代码。仓库保留了这版上游的源码和测试数据，省略了 GitHub Actions 工作流。

| 模块 | 改动 | 提交 |
|---|---|---|
| 格点积分 | 在同一结构下复用轨道值，用局部矩阵乘法计算密度和势矩阵 | [99005d97](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81) |
| 格点积分 | 按轨道对的数量划分积分区域，负责积分的进程与 FFT 进程交换数据 | [4178e176](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4178e176813a820f4112b7c375fa1a8bb0bb8f5a) |
| 格点积分 | 对倒空间的 G² 分组，并按网格尺寸选择积分块大小 | [ebcf38a4](https://github.com/memii-x/abacus-lcao-cpu-review/commit/ebcf38a4c94e923c7a2d3a1138c5ff19bbcfe787) · [分块成本相同时保留原块](https://github.com/memii-x/abacus-lcao-cpu-review/commit/92cb98d2b14098ce684a1c84511ab4912c6da2b8) |
| 格点积分 | 按自旋分量处理密度矩阵，调整格点求力和输出时的数据传递 | [d7f3b8c5](https://github.com/memii-x/abacus-lcao-cpu-review/commit/d7f3b8c5841ff153f95572aa0d90f041747820d0) |
| 格点积分 | 为 KS 计算、实空间波函数和分波电荷准备对应的网格 | [8ac512fb](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8ac512fbad5cdc69694264124ae5f547e2b2b995) |
| 密度矩阵 | 把各 k 点的密度矩阵变换到实空间 | [0ca5ba2c](https://github.com/memii-x/abacus-lcao-cpu-review/commit/0ca5ba2c1c3ad081ab515a97cfd9f5eb7e9c11af) · [按需复用周期像相位](https://github.com/memii-x/abacus-lcao-cpu-review/commit/a4c0f3714705777a6c6c30ea8c70e221959d4723) |
| FFT | 把多条一维 FFT 合成一批执行 | [deb4fa6e](https://github.com/memii-x/abacus-lcao-cpu-review/commit/deb4fa6e928bbcacc9ada2259c1529d9626ff070) |
| FFT | 同一节点的进程用共享内存交换 FFT 数据 | [f1581405](https://github.com/memii-x/abacus-lcao-cpu-review/commit/f1581405771dc7473ffdc3e35a9eb0888b4cb778) |
| 有效势 | 计算 Hartree 势和密度梯度时复用已有的密度频谱 | [e8d2c30d](https://github.com/memii-x/abacus-lcao-cpu-review/commit/e8d2c30de4c3bfc01067a67a952f30070c8164ab) |
| 有效势 | 合并 PBE 的逐点计算，非共线梯度中把两个实数场打包后做一次 FFT | [49488c74](https://github.com/memii-x/abacus-lcao-cpu-review/commit/49488c741e22e2988b8bdb284fae162c2c70428a) |
| 双中心积分 | 在不同磁量子数之间复用径向插值，跳过系数为零的角动量组合 | [0b6105da](https://github.com/memii-x/abacus-lcao-cpu-review/commit/0b6105daad63e1fe72a2bffee281b288f9531d63) |
| 位置矩阵 | 分批建立位置算符的径向积分表，复用角向计算 | [8d2082a8](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8d2082a8a7f3acdbb30e60f28020c080be2138d3) |
| 非局域赝势 | 把投影及其导数组织成矩阵乘法 | [9ea57d24](https://github.com/memii-x/abacus-lcao-cpu-review/commit/9ea57d247d7fed6dfdeba6c65fad27dd4c0c674a) |
| 原子力 | 计算倒空间力时复用结构因子中的相位 | [00f80e26](https://github.com/memii-x/abacus-lcao-cpu-review/commit/00f80e26c25da1b8280698d48b22ccb5cf0b8b12) · [校验晶格、原子位置和 G 向量](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b61da10ec9a219ba43c4d0a6dc52de880b15da1b) |
| 初始化 | 复用原子电荷和芯电荷的径向变换结果 | [c5a46790](https://github.com/memii-x/abacus-lcao-cpu-review/commit/c5a46790edaff998f81530b933d2e44f8c05479b) |
| 初始化 | 做单点 SCF 时跳过用不到的离子步电荷外推历史 | [9c5d692b](https://github.com/memii-x/abacus-lcao-cpu-review/commit/9c5d692b91c6f4ca076f462a33a868e193e8c281) |
| 初始化 | 按固定顺序生成原子邻接表 | [74265c9d](https://github.com/memii-x/abacus-lcao-cpu-review/commit/74265c9d2f2d4b07278c8c7ebe0d47c076c48c05) |
| 并行与存储 | 调整轨道的进程分布，保持同一轨道的两个自旋分量成对 | [7f40d101](https://github.com/memii-x/abacus-lcao-cpu-review/commit/7f40d1014ae3457636b327c14f17a129c1f6c214) |
| 并行与存储 | 收集各进程长度不同的数据 | [b65f205e](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b65f205e67540674056e5b3772ac32611afa3a7b) |
| 并行与存储 | 按本地行数和块大小分配分布式 LU 主元数组，处理空列 | [77399512](https://github.com/memii-x/abacus-lcao-cpu-review/commit/77399512d5f0df49955a72dccee67c0af4222df9) |
| 读写 | 分批读写二进制电荷文件，检查倒格矢顺序和记录完整性 | [2a663651](https://github.com/memii-x/abacus-lcao-cpu-review/commit/2a6636516faa9fafd7e6b9289ad4a602119d74bd) |
| 读写 | 按整条能带写出数值原子轨道基组下的波函数系数 | [19c1cd36](https://github.com/memii-x/abacus-lcao-cpu-review/commit/19c1cd3624c2fab14f80c5714686d931b804cc18) |
| 静态极化 | 按自旋处理 Berry 相位，满足条件时在本地求解短 k 点串 | [7383c423](https://github.com/memii-x/abacus-lcao-cpu-review/commit/7383c42306dea7544e56c4f01d09c6736c5b8ec6) |
| 公共设置 | 读取优化开关，补充高阶球贝塞尔变换的回归测试 | [ff250991](https://github.com/memii-x/abacus-lcao-cpu-review/commit/ff25099120f1d4e7234b0fafe6140e2f19b5c951) |

<details>
<summary>其他模块在什么情况下会用到这些改动？</summary>

### 密度矩阵和力

[密度矩阵变换](../../source/source_estate/module_dm/dmr_phases.h)中，每个线程只在这次变换内保存用过的相位。查询时逐一核对周期像的三个带符号整数，遇到冲突就重算。只请求一个 k 点时只算该列。每进程给这项缓存留出 8 MiB。空间不够、只有一个原子对或另有附加相位时直接计算。`CPU_DMR` 中的 `hits` 和 `misses` 只统计实际查询缓存的次数。

[格点求力](../../source/source_hamilt/module_gint/gint_fvl.cpp)保留对轨道值和导数各自的四点插值。同时求力和应力时，二者共用一次矩阵收缩。非局域实投影的批量计算用于不求应力的非旋量力。其他组合按原方法计算所需的力和应力。

倒空间力可以复用结构因子中的相位。程序会核对晶格、原子位置、单位谐波、整数 Miller 指标和 G 向量。比较点积时，舍入误差的容许范围由各乘积绝对值之和决定。如果数据不匹配或出现非有限值，程序会直接算正弦和余弦。可查 `CPU_GRID_FORCE shells`、`CPU_PROJECTORS` 和 `CPU_FORCE phases`。

### 交换关联、FFT 和位置矩阵

[PBE 逐点计算和梯度变换](../../source/source_estate/module_charge/xc_grid_share.h)分别判断。前者核对泛函，后者检查精度、网格和每个 G 是否都有对应的 −G。单独计算交换关联势时，没有预存的 Hartree 频谱也可以将两个实数场配对变换。

FFT 共享内存转置要求参与进程在同一节点上，且双精度电荷网格布局相容。首次使用时，正反两个方向各与原转置核对一次。相关日志有 `CPU_XC`、`CPU_FFT_EXCHANGE`、`CPU_FFT executing=lines` 和 `CPU_TWO_CENTER`。要看 `CPU_POSITION`，还需在输入里请求 `out_mat_r`。

### 电荷和波函数文件

[电荷文件](../../source/source_estate/module_charge/chg_rhog_io.cpp)按原有记录顺序分批汇集，复数数据每批最多 16 MiB。复写时逐项核对 Miller 指标，读入时先检查整份文件再分发。二进制文件不可用时会尝试 cube 文件。两者都无效时，`init_chg file` 报错，`auto` 可以改用原子电荷。二进制 NAO 波函数按整条能带写出。

旧的单通道电荷文件读入双通道计算时，第一通道保留原值，第二通道补零。如果要用共线计算复现非磁初态，请准备两个自旋通道各占一半的电荷文件。

### 静态 Berry 相位

[静态极化](../../source/source_io/module_unk/berry_strings.h)沿用一阶位置矩，需要完整 k 点网格。同一自旋通道内，各 k 点的占据带数必须相同，两个通道之间可以不同。程序先把同一条横向串上两个自旋的行列式相乘，再取相位。四分量计算对两个旋量分量使用相同的空间算符。单点串跨越一个倒格矢。

短串可在进程内求解。内存、布局、串数或数值条件不合适时，所有进程一起改用分布式求解。遇到奇异矩阵或分数占据时，程序不会把结果作为有效极化输出。可以查看 `CPU_BERRY occupied` 和 `local_strings`。

</details>

<a id="1-最短复现路径"></a>

## 快速编译与小算例验证

如果只想看看程序在本机能否正常运行，可以先用仓库自带的 Si 和 CO 算例。依赖和 [32 原子测试](../../tools/cpu_scf/bench32/README.md#运行)相同。在仓库根目录执行，`../check-cpu` 须是尚未创建的目录。

```bash
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-cpu
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-cpu
```

看到 `PASS` 和 `PASS extended checks`，说明常规检查和扩展检查都通过了。结果目录保留输入、资源和程序的哈希值、`run.log` 及 `OUT.cpu`。失败时可以直接查对应算例。要再跑一遍，请换个新目录。

脚本固定用 4 个 MPI 进程，逐个检查进程 0 到 3 的日志。每进程默认 2 个 OpenMP 线程，可用 `OMP_NUM_THREADS` 调整。OpenBLAS 和 MKL 各用 1 个线程。程序本身允许其他并行布局。用 3 个和 6 个进程跑 CO 时，都实际调整了积分分区并计算了力。分区单元测试覆盖 2 到 8 个进程。

<details>
<summary>怎样和单独编译的基线版比较？</summary>

默认情况下，[小算例脚本](../../tools/cpu_scf/check.sh)用同一程序的 `off` 作为参照。关闭可选优化后，倒格矢分组、周期像的自旋指标转置、旋量轨道分布、LU 工作区、读档校验和静态极化等修正仍然保留。

如果希望比较移植前后的差异，可把独立编译的基线程序作为第三个参数传入。下面的命令使用同一套编译选项构建两份程序。

```bash
git worktree add --detach ../cpu-reference 985dd60a2881f8fd6b14379b3621e82253828e0d
bash tools/cpu_scf/build.sh ../build-cpu
bash tools/cpu_scf/build.sh --source ../cpu-reference ../build-reference
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-with-base ../build-reference/abacus_basic_para
```

构建脚本默认打开 LCAO、MPI、OpenMP 和 Libxc，关闭 ELPA、LibRI 和单元测试目标。找不到 Libxc 时，在两条构建命令末尾都加上本机对应的路径，例如 `-DLibxc_DIR=/usr/share/cmake/Libxc`。

Si 的自洽阈值为 10⁻⁸，CO 为 10⁻¹⁰。早期用 10⁻⁸ 跑 CO 时，关闭优化后与独立基线的力分量仍相差 1.39×10⁻⁶ eV/Å，因此收紧了 CO 的自洽阈值。两例的判据保持不变，总能差不超过 10⁻⁷ eV，任一力分量差不超过 10⁻⁶ eV/Å。脚本还检查自洽收敛、实际执行的代码、密度和矩阵输出。

</details>

## 已检查的范围

这些小算例覆盖了共线、无 SOC 的四分量、SOC+U、两种 U 接口、应力、ELF、dH 和波函数输出的部分组合。旧版 U 接口计算力和应力时仍受上游输入条件限制。测试使用单节点 CPU、LP64 和 Libxc，没有测试 GPU、多节点和 ILP64，也没有启用 LibRI。

| 算例 | 观察结果 |
|---|---|
| CO，四进程后处理 | 同一份存档生成的 6 个波函数 cube 文件逐值一致，2 个分波电荷 cube 文件的最大差约为 10⁻¹⁷。 |
| Si，8 个 k 点，二进制波函数 | 核对能级、占据和按占据加权的密度矩阵。密度矩阵最大差小于 10⁻¹⁴。简并能带的波函数可以相差相位或在子空间内旋转。 |
| 非磁 Si，沿第三个晶格方向的电子相位 | 标量 4 带、共线 4+4 带、无 SOC 旋量 8 带，进程内和分布式求解均输出 −0.03997。尚未用两个自旋通道占据数不同的磁性材料核对。 |
| CO，两个不同的原子构型 | 每次改变结构后，四个进程都重新分配积分，最大力分量差为 6×10⁻¹⁰ eV/Å。 |
| 非共线 Fe | 自洽阈值取 10⁻⁸ 时，扣除平均力之前，合力分量曾相差约 2.41×10⁻⁶ eV/Å。收紧至 10⁻¹⁰ 后，两次短测都低于 4×10⁻⁹ eV/Å。尚未定位到具体改动。 |

<a id="3-历史小算例对照"></a>

<details>
<summary>早期 Si、CO 的对照记录及其局限</summary>

早期的 `2160f0bf3` 和 `c10318040` 都有同一处高阶球贝塞尔递推误差。两份结果彼此吻合，只能说明这两个版本在相同输入下得到接近的结果。[当前计时](../../tools/cpu_scf/bench32/README.md)已在两边使用同一份修正。

这组旧测试用 4 个 MPI 进程，每进程 2 个线程。[Si 输入](../../tests/03_NAO_multik/scf_pp_upf1)来自仓库，CO 是真空盒中偏离中心的双原子分子。两例均为标量 LCAO SCF，使用 ScaLAPACK，截断能 25 Ry，自洽阈值 10⁻⁸，`symmetry=-1`，计算原子力。

| 算例 | 实际行为 | on 对未改动基线的能量差 eV | 最大力差 eV/Å |
|---|---|---:|---:|
| Si，8 k，kpar 2 | 每池 4 k，保留原 FFT 分区，使用轨道缓存 | 8.53×10⁻¹⁴ | 输出精度内为 0 |
| CO，2 k，kpar 1 | 4 个积分区全部启用，重分区前有 2 个空进程 | 1.14×10⁻¹³ | 输出精度内为 0 |
| CO，仅将 kpar 改成 2 | 每池 1 k，重分区后在新分区上求力 | 1.14×10⁻¹³ | 1×10⁻¹⁰ |
| CO，kpar 2，增加密度与矩阵输出 | 额外核对位置表与输出值 | 1.36×10⁻¹² | 1×10⁻¹⁰ |

主测试中 CO 最忙进程的估算工作量从 846690 降到 346281。四进程各有 29 次势导入和 28 次密度导出。扩展测试比较 373248 个密度值，打印值最大差 3×10⁻¹³。H(R)、S(R)、r(R) 文本数值最大差分别为 2×10⁻¹²、0、6.99×10⁻¹⁷。另以 Open MPI 多程序方式让一个进程关闭、三个进程请求 boxes，确认全组保留原布局且收敛。

同一轮 Si 的 cal_gint_vl 与 cal_gint_rho 合计约 0.25→0.20 秒，CO 约 0.13→0.08 秒。ESolver_KS.runner 分别约 0.35→0.29 秒和 0.75→0.84 秒。单次小算例的计时受调度、初始化和通信影响，CO 的整个求解阶段反而较慢。网格计时不含全部外部交换，不能外推实际生产收益。

</details>
