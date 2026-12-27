# LCAO 公共模块的实现与验证

[各项收益和评审建议](cpu_optimization_review.md) · [SCF 性能对照](../../README.md#常规-scf-性能对照) · [模块与提交索引](#逐模块审查) · [小算例验证](#快速编译与小算例验证) · [性能测试方法](../../tools/cpu_scf/bench32/README.md)

格点积分优化分别减少进程内的重复计算（`local`）和进程间的负载差异（`boxes`）。这两项可以独立启用。要测负载均衡在其他优化已经开启时还能省多少时间，请看[只改变积分分工的三维对照](../../tools/cpu_scf/grid_balance/README.md)。

<a id="哪些量可以复用"></a>

## 格点轨道值复用

[局部矩阵计算](../../source/source_hamilt/module_gint/scalar_grid.cpp)按网格块缓存轨道值及其索引。结构和网格不变时，后续自洽迭代复用这些数据，并使用当前轮的密度矩阵和局域势完成积分。

- **密度重建**利用矩阵的对称性，将成对的非对角块贡献合并为其中一项的两倍。
- **局域势积分**由各线程分别计算上三角原子块。第一个线程直接写入本轮新建的局域势矩阵，其他线程使用独立缓冲区。合并时只遍历上三角原子块，同一原子的正负周期像都保留。

两项计算均保留轨道所属的周期像。[建表](../../source/source_hamilt/module_gint/scalar_grid.cpp)时，当前矩阵的元素总数只需统计一次，各网格块仍分别检查偏移、维数和周期像。

程序仅在双精度计算、矩阵布局兼容、网格块内有轨道覆盖且工作区充足时使用缓存。每进程的缓存空间按 512 MiB 的上限估算。Gamma-only 矩阵已合并周期像，沿用原算法。

<a id="2-积分网格和-k-点如何分工"></a>
<a id="为什么不直接把网格均分"></a>

## 积分分区与进程间通信

FFT 把空间切成若干层。默认每个进程也负责自己那几层的积分，省去了交接局域势和密度的步骤。网格点均匀分布时，各进程负责的轨道对数量仍可能相差较大。例如，[单层硅烯](../../tools/cpu_scf/bench32/sheet32)的 4 个进程均参与 FFT，其中 2 个进程原本只覆盖真空区域，没有轨道积分任务。

程序保留原有的 FFT 分区，在网格初始化时单独确定积分分区。保留原分区与调整分区都可以减少局部矩阵的存储量。若两原子的相应周期像从未出现在同一个本地网格块中，该进程就无须收发这对周期像的矩阵块。[支撑范围检查](../../source/source_hamilt/module_gint/grid_support.h)按两个像的平移矢量之差匹配，作用于积分用的局部矩阵，求解器的矩阵仍然完整。

**先保留原分区，再比较两种可行切法。** 决策只发生在几何和网格建立时。SCF 中不根据上轮耗时改分区。不同进程的设置、FFT 所有权或网格尺寸不满足条件时，沿用原分区。局部矩阵计算仍可单独启用。

1. [生成候选](../../source/source_hamilt/module_gint/grid_boxes.h)。按每个网格块的轨道数平方累计负载，先寻找较好的矩形切法，优先把重叠区域留在原进程。矩形之间粗排时，沿用读写量估算与按跨进程流量折算的 15% 余量。再按 z 层、x 列的次序累加负载，寻找分界层内的切法。允许相邻进程保存同一层的局域势，每列只由一个进程积分。即使矩形可行，也会比较分列方案，重复的候选只算一次。
2. [建立临时映射](../../source/source_hamilt/module_gint/grid_planner.cpp)。原分区及可行方案分别统计活跃网格块、轨道乘积范围、原子对及周期像索引、局部矩阵元素。对需要交换的方案，还按实际链路计算打包、解包、清零和跨进程的传输量。只为选中的分区分配传输缓冲区。统计支撑时不分配整套候选数值矩阵。
3. [比较代价](../../source/source_hamilt/module_gint/grid_cost.cpp)。对长矩阵乘法、小矩阵调用次数和内存读写量分别估算。三种估算都支持调整才换分区。所有进程按同一份划分投票，根进程汇总并广播决定。提交前复核网格块覆盖宽度，准备失败则跳过该候选，最终分配或支撑检查失败保留原分区。
4. [执行交换](../../source/source_hamilt/module_gint/divide_info.cpp)。负责 FFT 的进程传入局域势，积分进程传回密度增量。分区改变时，求力和已接入的读者继续使用相应的映射。未跨分区的数据没有这一步额外通信。

<details>
<summary>如何解释分区分数</summary>

`CPU_GRID_COST` 的各项为比较方案用的相对量。分数不表示秒数，不能把几个分数相加当作实际耗时。

- `arithmetic` 取最重进程的行区间乘积估值，并按可用线程及活跃块数折算。各像从首个到最后一个覆盖点形成区间，区间内部可能有空点。计算还考虑完整对角乘法及轨道缩放和点积。`dispatch` 另按小乘法启动次数衡量，使用该几何的平均每次乘积量换算。
- `elements` 与 `peak_elements` 是各进程有序原子对和周期像构成的标量矩阵元素总量与峰值，含不同进程的副本。`matrix` 同时考虑最忙进程和平均驻留量，加入发往各进程的原子对索引。旋量按一次交换四个复数、对应四个实场折算。轨道分布的具体离散索引和互连拓扑仍可能影响实际耗时。
- `wire` 为一次场分发在所有进程的发送与接收元素合计，单位为双精度数。单向实际发送字节合计为 `wire × 8 ÷ 2`。`exchange` 还考虑本地复制和通信对象的个数。`streaming` 估算轨道、矩阵与网格交换的带宽压力，包含最忙进程和全体的平均交换量。
- 相对原分区，取两种计算负载的较大增量，加上矩阵与额外交换的增量。另将相对读写量变化按原分区分数折算。两者的较大值即 `delta`。选取负值最小的方案，与原分区在数值舍入内持平时留在原分区。没有候选通过初筛时可能没有分数行。原分区依然需要常规矩阵转换。
- 权重用缓存行、页和读写次数近似，不能覆盖每一种硬件。细评最多比较原分区和两种切法，未遍历全部划分。建表本身、对角化、输出及工作站上其他任务的波动都要在实测中另查。

</details>

留在本进程的数据直接拷贝。跨进程的连续数据可直接发送，局域势的连续区间也可直接接收。密度需要累加到已有结果上。对于含空块的传输区间，若可省下的传输量超过两端索引表的大小，程序只传有轨道覆盖的部分。空块判断仅用于原子轨道积分，FFT 仍计算完整网格。

[矩阵转换](../../source/source_hamilt/module_hcontainer/func_transfer.cpp)在两种分区下都要执行。`on` 在单次转换内只生成一次相同的原子对索引，按各进程的轨道分布分别生成返回索引。每个有效发送位置在发送前填满，每个接收位置由 MPI 写入，实数缓冲区省掉预先清零。保持发送区域独立、接收顺序固定，未跨轮保留旧数据。

`kpar` 控制 LCAO 对角化的 k 点分组。[网格初始化](../../source/source_esolver/lcao_grid.h)依据各进程实际持有的电荷网格判断能否重分区。SCF、NSCF、MD 和结构优化在每次建立新结构时重新判断，`get_wf` 和 `get_pchg` 使用各自的输出网格。

<a id="怎样看出程序用了哪项优化"></a>

## 优化选项与运行日志

启动 MPI 前，所有进程应设置相同的 `ABACUS_CPU_SCF` 值。修改设置后需重新启动程序，无需更改 `INPUT`。

| 设置 | 复用轨道值 | 重新分配积分 | 其他可选优化 |
|---|---|---|---|
| 未设置或 `off` | 关 | 关 | 关 |
| `local` | 开 | 关 | 关 |
| `boxes` | 关 | 开 | 关 |
| `on` | 开 | 开 | 开 |

表中的“开”表示程序根据实际计算条件判断是否采用该项优化。`local`、`boxes` 和 `on` 均按原子种类并行判断轨道覆盖范围，并在确定覆盖关系后提前结束扫描。

**单独评估负载均衡**时，两次都设置 `ABACUS_CPU_SCF=on`。其他 CPU 优化条件保持相同，只改变下面一项。

| `ABACUS_CPU_GRID_BALANCE` | 积分工作由谁负责 | 如何核对 |
|---|---|---|
| `off` | 沿用 FFT 分给各进程的网格，跳过分区搜索 | MPI 日志出现 `CPU_GRID balance=off reason=fixed_by_user` |
| `auto` 或未设置 | 程序比较成本，决定是否重新分工 | `CPU_GRID_BOX` 的 `active=1` 表示实际调整，`active=0` 表示仍按原分区积分 |

该变量只接受小写 `off` 作为禁止重分区的指令，不能单独开启优化。在 MPI 判断可行性时，只要有一个进程不参加，整个通信域都保持原有分区。固定分工仍然允许轨道复用、局部矩阵裁剪和矩阵转换优化。可从 `CPU_GRID_CALL density=panels` 核实密度重建是否使用缓存。比较 `local` 和 `on` 时还会改变 FFT、投影等其他模块的开关。

按[首页的 32 原子测试方法](../../README.md#测试方法)完成计算后，可用以下命令提取第一轮测试的分区和缓存记录。

```bash
grep -hE 'CPU_GRID_BOX |CPU_GRID_CALL |CPU_GRID balance=' ../cpu32/results/r1/si32/on/run.log | head
grep -hE 'CPU_GRID_BOX |CPU_GRID_CALL |CPU_GRID balance=' ../cpu32/results/r1/sheet32/on/run.log | head
```

| 检查项 | 日志标识及含义 |
|---|---|
| 分区估算 | `CPU_GRID_COST` 按 `native`（原分区）、`rectangle`（矩形）、`columns`（按列）分别给出代价。实际采用的方案见 `CPU_GRID_BOX layout`。[导出逐进程记录](../../tools/cpu_scf/bench32/README.md#查看自己的积分分区)。 |
| 积分分区 | `CPU_GRID_BOX` 中的 `active=1` 表示已调整。`insufficient_gain` 表示预期收益不足，保留原分区。 |
| 轨道值复用 | `CPU_GRID_CALL density=panels` 和 `CPU_GRID_CALL potential=panels` 分别对应密度重建和局域势积分。 |
| 分界层 | `CPU_GRID_COLUMNS` 列出该进程负责的列。列号按 z 层、x 列排列，从 `first` 起，到 `past` 之前为止。各进程的存储范围可以重叠，负责的列互不重叠。 |
| 矩阵与传输 | `CPU_GRID_SUPPORT skipped_elements` 是一次建表省去的局部矩阵元素数，调整分区前后两次建表的数值不可相加。`CPU_GRID_EXCHANGE skipped_bytes` 是相对于矩形交叠区每次发送势场少传的字节数。 |
| 数据交换与求力 | `CPU_GRID_EXCHANGE` 记录势和密度的交换次数，`CPU_GRID_FORCE mapped=1` 表示求力也使用了新分区。 |
| 积分块尺寸 | `CPU_GRID_TILES` 列出调整前后的块大小。合法的 `bx`、`by`、`bz` 输入优先，FFT 网格尺寸保持不变。 |
| 对角化分组 | `CPU_DIAG` 列出进程所在的 k 点组和本地 k 点数。它不记录工作区扩容或重复求解次数。 |

## 性能收益的适用条件

下表按影响性能的主要因素归类，供选择评审算例时参考。各类优化可同时作用于同一计算过程。

| 主要因素 | 涉及的改动 | 建议比较的指标 |
|---|---|---|
| 重复计算量 | 轨道值缓存、双中心积分、非局域投影、密度频谱复用 | 结构与网格不变时的重复调用次数、缓存复用次数，以及包含准备开销的累计用时 |
| 重正交工作区不足 | [ScaLAPACK 逐 k 点保存空间需求](#逐-k-点复用对角化工作区需求) | 排除工作区查询后各 k 点的实际求解次数、同样自洽轮数的整次用时 |
| 工作量与数据分布 | MPI 积分分区、倒空间力相位复用、芯电荷力并行 | 最忙进程的工作量、进程间差异、数据搬运量和总墙时 |
| 硬件与并行布局 | FFT 批宽、共享内存转置、积分块形状 | 线程数、绑核方式、FFT 线长和批次数，以及不同执行顺序下的计时差异 |

### 积分负载与材料维度

当 FFT 网格沿 z 方向分片时，带有 z 向真空层的二维体系较容易出现积分负载不均。实际负载由轨道截断范围与各分片的交叠决定。即使原子数、真空层厚度和原子间相对位置均相同，整体平移或改变 MPI 进程数也可能改变负载分布。均匀体相通常可保留原分区，三维体系中若存在大面积空隙，也可能需要重新分区。

`CPU_GRID_BOX` 的 `old_work` 和 `new_work` 是轨道对工作量的估计值。判断重分区效果时，应结合各进程的计算和通信耗时，并以相同输入、相同布局下的整次墙时评估实际收益。原先负载较轻的进程在重分区后承担了更多任务，其局部计算用时可能增加，等待其他进程的时间则可能缩短。

[分配策略的补充对照](../../tools/cpu_scf/bench32/README.md#分配策略的补充对照) · [逐进程计时](../../tools/cpu_scf/bench32/README.md#偏移硅烯的逐进程计时)

## 逐 k 点复用对角化工作区需求

普通 LCAO 自洽使用 `scalapack_gvx` 且各进程都启用 `ABACUS_CPU_SCF=on` 时，[求解器](../../source/source_hsolver/hsolver_lcao.cpp)为每个 k 点及自旋序号保存一个额外列数。单组用本组序号，多组用分组前的序号。[每次自洽开始](../../source/source_esolver/esolver_ks_lcao.cpp)时清空记录。是否重新分配格点不影响这项优化。

[驱动](../../source/source_hsolver/diago_scalapack.cpp)每轮重新查询基础空间。仅当 `INFO=2` 时，按 `ICLUSTR` 返回的最大簇跨度扩容，求解成功后才更新记录。记录不包含矩阵、波函数或工作数组。无有效增长、大小溢出或其他求解错误会报错。

[工作区实现](../../source/source_hsolver/gvx_workspace.h) · [单元测试](../../source/source_hsolver/test/test_gvx_workspace.cpp) · [复数驱动说明](https://netlib.org/scalapack/explore-html/d7/dff/pzhegvx_8f_source.html#l00344) · [实数驱动说明](https://netlib.org/scalapack/explore-html/db/d5b/pdsygvx_8f_source.html#l00303)

## 逐模块审查

[审阅分支](https://github.com/memii-x/abacus-lcao-cpu-review/commits/review/cpu-by-module)以 [`985dd60`](https://github.com/memii-x/abacus-lcao-cpu-review/commit/985dd60a2881f8fd6b14379b3621e82253828e0d) 为基线。下表保留原始 24 个主题。编译测试请使用 `main` 的完整工程。仓库省略了 GitHub Actions 工作流。

后续改动可单独审查，包括[积分分区与矩阵转换](cpu_optimization_review.md#格点优化的分项提交)和 ScaLAPACK 工作区复用（[主分支](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b8374211ae10f2a8281ec0e76d450a4fb94c3d36) · [审阅分支](https://github.com/memii-x/abacus-lcao-cpu-review/commit/30c1ed7f3dc6a577a7e4a5d1053732c10718f0de) · [实测](../../tools/cpu_scf/grid_balance/solver.md)）。

| 模块 | 改动 | 提交 |
|---|---|---|
| 格点积分 | 在同一结构下复用轨道值，用局部矩阵乘法计算密度和势矩阵 | [99005d97](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81) · [局部矩阵](https://github.com/memii-x/abacus-lcao-cpu-review/commit/e0c107f07053be56184248b44d1836647491b7cf) |
| 格点积分 | 按轨道对的数量划分积分区域，负责积分的进程与 FFT 进程交换数据 | [4178e176](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4178e176813a820f4112b7c375fa1a8bb0bb8f5a) · [计入打包与通信开销](https://github.com/memii-x/abacus-lcao-cpu-review/commit/40527ca246d6456b6cb4442a840617666f76f0b5) · [工作量与成本](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4f7959e003869398fa13e4bc4e4e5dd4507a7336) · [分区与交换](https://github.com/memii-x/abacus-lcao-cpu-review/commit/bd1cf34db3b83290678853285936cb8f766f813d) · [单独对照](https://github.com/memii-x/abacus-lcao-cpu-review/commit/d736135fe767b1881a699d5d056f66a2d27fba41) |
| 格点积分 | 对倒空间的 G² 分组，并按网格尺寸选择积分块大小 | [ebcf38a4](https://github.com/memii-x/abacus-lcao-cpu-review/commit/ebcf38a4c94e923c7a2d3a1138c5ff19bbcfe787) · [分块成本相同时保留原块](https://github.com/memii-x/abacus-lcao-cpu-review/commit/92cb98d2b14098ce684a1c84511ab4912c6da2b8) |
| 格点积分 | 按自旋分量处理密度矩阵，调整格点求力和输出时的数据传递 | [d7f3b8c5](https://github.com/memii-x/abacus-lcao-cpu-review/commit/d7f3b8c5841ff153f95572aa0d90f041747820d0) |
| 格点积分 | 为 KS 计算、实空间波函数和分波电荷准备对应的网格 | [8ac512fb](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8ac512fbad5cdc69694264124ae5f547e2b2b995) |
| 密度矩阵 | 把各 k 点的密度矩阵变换到实空间 | [0ca5ba2c](https://github.com/memii-x/abacus-lcao-cpu-review/commit/0ca5ba2c1c3ad081ab515a97cfd9f5eb7e9c11af) · [按需复用周期像相位](https://github.com/memii-x/abacus-lcao-cpu-review/commit/a4c0f3714705777a6c6c30ea8c70e221959d4723) |
| FFT | 把多条一维 FFT 合成一批执行 | [deb4fa6e](https://github.com/memii-x/abacus-lcao-cpu-review/commit/deb4fa6e928bbcacc9ada2259c1529d9626ff070) · [根据线长、条数和线程数选择批宽](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8129b3a09da298dca61c0180a78b6c08d817b45c) |
| FFT | 同一节点的进程用共享内存交换 FFT 数据 | [f1581405](https://github.com/memii-x/abacus-lcao-cpu-review/commit/f1581405771dc7473ffdc3e35a9eb0888b4cb778) |
| 有效势 | 计算 Hartree 势和密度梯度时复用已有的密度频谱 | [e8d2c30d](https://github.com/memii-x/abacus-lcao-cpu-review/commit/e8d2c30de4c3bfc01067a67a952f30070c8164ab) |
| 有效势 | 合并 PBE 的逐点计算，非共线梯度中将两个实数场合并为一次复数 FFT | [49488c74](https://github.com/memii-x/abacus-lcao-cpu-review/commit/49488c741e22e2988b8bdb284fae162c2c70428a) |
| 双中心积分 | 在不同磁量子数之间复用径向插值，跳过系数为零的角动量组合 | [0b6105da](https://github.com/memii-x/abacus-lcao-cpu-review/commit/0b6105daad63e1fe72a2bffee281b288f9531d63) |
| 位置矩阵 | 分批建立位置算符的径向积分表，复用角向计算 | [8d2082a8](https://github.com/memii-x/abacus-lcao-cpu-review/commit/8d2082a8a7f3acdbb30e60f28020c080be2138d3) |
| 非局域赝势 | 把投影及其导数组织成矩阵乘法 | [9ea57d24](https://github.com/memii-x/abacus-lcao-cpu-review/commit/9ea57d247d7fed6dfdeba6c65fad27dd4c0c674a) |
| 原子力 | 计算倒空间力时复用结构因子中的相位 | [00f80e26](https://github.com/memii-x/abacus-lcao-cpu-review/commit/00f80e26c25da1b8280698d48b22ccb5cf0b8b12) · [校验晶格、原子位置和 G 向量](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b61da10ec9a219ba43c4d0a6dc52de880b15da1b) · [估算相位复用代价](https://github.com/memii-x/abacus-lcao-cpu-review/commit/cd8b165c366600ed520ff6ba371bb192ea369217) · [按原子数分配芯电荷力线程](https://github.com/memii-x/abacus-lcao-cpu-review/commit/1616d20ce095556761d19e41f8f57e4ea1bb0445) |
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
<summary>其他模块的实现与适用条件</summary>

### 密度矩阵和力

[密度矩阵变换](../../source/source_estate/module_dm/dmr_phases.h)中，每个线程在单次变换内按需缓存相位。查询时核对周期像的三个带符号整数索引，发生冲突时重新计算。单 k 点请求仅计算对应列。每进程的缓存预算为 8 MiB。空间不足、仅含一个原子对或存在附加相位时，程序直接计算相位。`CPU_DMR` 中的 `hits` 和 `misses` 只统计实际查询缓存的次数。

[格点求力](../../source/source_hamilt/module_gint/gint_fvl.cpp)保留对轨道值和导数各自的四点插值。同时计算原子力和应力时，二者共用一次矩阵收缩。非局域实投影的批量求力仅用于不计算应力的非旋量体系。其他组合按原方法计算所需的力和应力。

计算倒空间力时，程序根据本进程的 G 向量数、原子数、需要芯电荷修正的原子数以及自洽修正项，估算直接计算正弦、余弦的次数。只有预计计算量超过检查 G 向量和三个方向相位表的工作量，才尝试复用结构因子中的相位。程序会核对晶格、原子位置、单位谐波、整数 Miller 指标和 G 向量。比较点积时，舍入误差的容许范围由各乘积绝对值之和决定。如果数据不匹配或出现非有限值，程序直接计算正弦和余弦。相关日志标识为 `CPU_GRID_FORCE shells`、`CPU_PROJECTORS` 和 `CPU_FORCE phases`。

`CPU_FORCE` 的 `reason=bound` 表示已复用，`direct_cost` 表示选择直接计算，`unavailable` 表示校验或工作区条件不满足。`core_atoms` 是需要非线性芯电荷修正的原子总数。每种元素的芯电荷力分别按原子分配线程，线程数不超过该元素的原子数。只有一个原子或已在并行区时按串行计算。每个原子内部的 G 向量求和顺序保持不变。这项选择与能否复用相位无关。

### 交换关联、FFT 和位置矩阵

[PBE 逐点计算和梯度变换](../../source/source_estate/module_charge/xc_grid_share.h)分别判断。前者检查泛函类型，后者检查精度、网格及 G 与 −G 的配对关系。独立计算交换关联势时，两个实数场的配对变换无需预存 Hartree 频谱。

[本地一维 FFT](../../source/source_base/module_fft/fft_line_batch.h) 分别为 x、z 方向选择批宽。程序用条数 × 线长 × log₂(线长) 估算工作量，低于 8192 或原先只需一批时沿用完整的 FFT 计划。工作量较大但末批较短时，按线程数均分并将批宽向上取为 4 的倍数，保持复数数组的对齐方式。批次数充足时保留原批宽。`CPU_FFT_PLAN` 的 `xwidth` 或 `zwidth` 为 0 表示该方向沿用原计划。`CPU_FFT executing=lines` 表示实际执行了分批变换。

FFT 共享内存转置要求参与进程在同一节点上，且双精度电荷网格布局相容。首次使用时，正反两个方向各与原转置核对一次。相关日志有 `CPU_XC`、`CPU_FFT_EXCHANGE`、`CPU_FFT executing=lines` 和 `CPU_TWO_CENTER`。启用 `out_mat_r` 后，可通过 `CPU_POSITION` 检查位置矩阵的计算。

### 电荷和波函数文件

[电荷文件](../../source/source_estate/module_charge/chg_rhog_io.cpp)按原有记录顺序分批汇集，复数数据每批最多 16 MiB。复写时逐项核对 Miller 指标，读入时先检查整份文件再分发。二进制文件不可用时会尝试 cube 文件。两者都无效时，`init_chg file` 报错，`auto` 可以改用原子电荷。二进制 NAO 波函数按整条能带写出。

将已有的单通道电荷文件用于双通道计算时，第一通道保留原值，第二通道补零。使用共线计算复现非磁初态时，应为两个自旋通道各分配一半电荷。

### 静态 Berry 相位

[静态极化](../../source/source_io/module_unk/berry_strings.h)沿用一阶位置矩，需要完整 k 点网格。同一自旋通道内，各 k 点的占据带数必须相同，两个通道之间可以不同。程序先把同一条横向串上两个自旋的行列式相乘，再取相位。四分量计算对两个旋量分量使用相同的空间算符。单点串跨越一个倒格矢。

短串可在进程内求解。内存、布局、串数或数值条件不合适时，所有进程一起改用分布式求解。遇到奇异矩阵或分数占据时，程序不会把结果作为有效极化输出。相应的日志标识为 `CPU_BERRY occupied` 和 `local_strings`。

</details>

<a id="1-最短复现路径"></a>

## 快速编译与小算例验证

仓库提供 Si 和 CO 小算例，用于验证编译结果、数值一致性和优化选项。所需依赖与 [32 原子测试](../../tools/cpu_scf/bench32/README.md#运行)相同。以下命令在仓库根目录执行，`../check-cpu` 须是尚未创建的目录。

```bash
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-cpu
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-cpu
```

常规检查与扩展检查通过后，脚本分别输出 `PASS` 和 `PASS extended checks`。结果目录保留输入、资源和程序的哈希值、`run.log` 及 `OUT.cpu`。若检查失败，可在相应的算例目录中查阅日志。重复测试需另建结果目录。

脚本固定使用 4 个 MPI 进程，逐一检查进程 0 至 3 的日志。每进程默认 2 个 OpenMP 线程，可用 `OMP_NUM_THREADS` 调整。OpenBLAS 和 MKL 各用 1 个线程。实际计算支持其他并行布局。CO 算例在 3 个和 6 个进程下均完成了积分重分区和原子力计算。分区单元测试覆盖 2 到 8 个进程。

<details>
<summary>与独立编译的基线版对照</summary>

默认情况下，[小算例脚本](../../tools/cpu_scf/check.sh)用同一程序的 `off` 作为参照。关闭可选优化后，实数对角化在空间不足时仍按需扩容，本轮用过的空间大小不跨轮保存。倒格矢分组、周期像的自旋指标转置、旋量轨道分布、LU 工作区、读档校验和静态极化等修正仍然保留。

比较移植前后的差异时，将独立编译的基线程序作为第三个参数传入。以下命令使用相同的编译选项构建两版程序。

```bash
git worktree add --detach ../cpu-reference 985dd60a2881f8fd6b14379b3621e82253828e0d
bash tools/cpu_scf/build.sh ../build-cpu
bash tools/cpu_scf/build.sh --source ../cpu-reference ../build-reference
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-with-base ../build-reference/abacus_basic_para
```

构建脚本默认启用 LCAO、MPI、OpenMP 和 Libxc，关闭 ELPA、LibRI 和单元测试目标。若 CMake 无法定位 Libxc，需在两条构建命令末尾指定相同的安装路径，例如 `-DLibxc_DIR=/usr/share/cmake/Libxc`。

Si 的自洽阈值为 10⁻⁸，CO 为 10⁻¹⁰。早期 CO 测试采用 10⁻⁸ 时，关闭优化的程序与独立基线仍有 1.39×10⁻⁶ eV/Å 的力分量差异，因此将 CO 的自洽阈值收紧至 10⁻¹⁰。两例采用相同的数值判据，总能差不超过 10⁻⁷ eV，任一力分量差不超过 10⁻⁶ eV/Å。脚本还检查自洽收敛、实际执行的代码、密度和矩阵输出。

</details>

## 已检查的范围

小算例覆盖共线、无 SOC 的四分量、SOC+U、两种 U 接口、应力、ELF、dH 和波函数输出的部分组合。旧版 U 接口计算力和应力时仍受上游输入条件限制。测试使用单节点 CPU、LP64 和 Libxc，未启用 LibRI，未测试 GPU、多节点或 ILP64。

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

早期版本 `2160f0bf3` 和 `c10318040` 存在相同的高阶球贝塞尔递推误差。两版对照无法检出该误差。[当前计时](../../tools/cpu_scf/bench32/README.md)中，两版均已修正该误差。

早期测试采用 4 个 MPI 进程，每进程 2 个线程。[Si 输入](../../tests/03_NAO_multik/scf_pp_upf1)来自仓库，CO 是真空盒中偏离中心的双原子分子。两例均为标量 LCAO SCF，使用 ScaLAPACK，截断能 25 Ry，自洽阈值 10⁻⁸，`symmetry=-1`，计算原子力。

| 算例 | 实际行为 | on 对未改动基线的能量差 eV | 最大力差 eV/Å |
|---|---|---:|---:|
| Si，8 k，kpar 2 | 每池 4 k，保留原 FFT 分区，使用轨道缓存 | 8.53×10⁻¹⁴ | 输出精度内为 0 |
| CO，2 k，kpar 1 | 4 个积分区全部启用，重分区前有 2 个空进程 | 1.14×10⁻¹³ | 输出精度内为 0 |
| CO，仅将 kpar 改成 2 | 每池 1 k，重分区后在新分区上求力 | 1.14×10⁻¹³ | 1×10⁻¹⁰ |
| CO，kpar 2，增加密度与矩阵输出 | 额外核对位置表与输出值 | 1.36×10⁻¹² | 1×10⁻¹⁰ |

主测试中 CO 最忙进程的估算工作量从 846690 降到 346281。四进程各有 29 次势导入和 28 次密度导出。扩展测试比较 373248 个密度值，打印值最大差 3×10⁻¹³。H(R)、S(R)、r(R) 文本数值最大差分别为 2×10⁻¹²、0、6.99×10⁻¹⁷。另用 Open MPI 多程序模式为 1 个进程指定 `off`，为其余 3 个进程指定 `boxes`。全组保留原布局并收敛。

同一轮测试中，Si 和 CO 的格点积分用时（`cal_gint_vl` 与 `cal_gint_rho` 之和）分别从 0.25 秒降至 0.20 秒、从 0.13 秒降至 0.08 秒。`ESolver_KS.runner` 计时在 Si 中从 0.35 秒降至 0.29 秒，在 CO 中从 0.75 秒增至 0.84 秒。格点计时未涵盖全部数据交换，单次短测也易受调度和初始化开销影响。

</details>
