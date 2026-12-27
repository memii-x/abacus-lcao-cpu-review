# 只测 MPI 负载均衡

这个测试回答一个问题。**其他优化已经开启，让程序重新分配格点积分，还能节省多少时间？**

同一程序、同一套输入跑两次。第一次各进程只在自己负责的 FFT 网格上积分。第二次允许程序按工作量选择分工。然后调换先后顺序，再做一对。两边都启用轨道缓存、局部矩阵计算、矩阵转换等优化，也都计算力并写出电荷。这里的 `off` 只关掉负载均衡。

## 直接运行

在有 8 个可用逻辑 CPU 的 Linux 单节点上，从仓库根目录执行。需要[编译依赖](../bench32/README.md#运行)、Open MPI 和 Python 3.8 以上版本。脚本只使用 Python 标准库。已有当前版本的可执行文件时，跳过第一行即可。

```bash
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-cpu
python3 -B tools/cpu_scf/grid_balance/run.py ../balance-results --binary ../build-cpu/abacus_basic_para
cat ../balance-results/runs.csv
```

输出目录必须是新目录。只测一个算例可在第二行末尾加 `--case layered` 或 `--case doped`。已有完整原始结果时，用以下命令重新检查并输出摘要。若原来只测了一例，带上相同的 `--case` 参数。

```bash
python3 -B tools/cpu_scf/grid_balance/run.py ../balance-results --report-only
```

## 计算条件与核验

- [分层排布的 Si₃₂Ge₁₆](layered) 和 [锗集中在一个角区的 Si₅₆Ge₈](doped) 都是人工构造的三维周期算例。锗原子采用轨道数更多、截断半径更大的基组。改变锗的位置会改变网格上需要计算的轨道对分布。参数用于工程对照，未做材料性质的收敛研究。
- 两例均为 LCAO、标量 PBE、2 × 1 × 1 的 k 网格，关闭对称性约化，电子收敛阈值为 10⁻⁸，使用 ScaLAPACK。分别用 3 和 4 个 MPI 进程，`kpar` 分别为 1 和 2。每个 MPI 进程绑定两个逻辑 CPU，使用两个 OpenMP 线程，BLAS 单线程。每次从原子电荷开始。
- 两边均设置 `ABACUS_CPU_SCF=on`。只改变 `ABACUS_CPU_GRID_BALANCE`，设置 `off` 时跳过分区搜索，设置 `auto` 时比较原分区与可行的新分区。改为比较 `ABACUS_CPU_SCF=off` 和 `on` 会同时改变许多模块，见[32 原子历史对照](../bench32/README.md)。
- 脚本校验二进制和输入哈希、绑核、电子迭代次数、轨道复用、实际选用的分区和求力时的网格映射。要求两边总能之差不超过 10⁻⁷ eV，任一力分量差不超过 10⁻⁶ eV/Å，并按同一 G 向量顺序逐项比较存档中的复电荷，最大绝对差不超过 10⁻⁸。

## 时间和日志怎么看

1. **实际分工**。先看 `runs.csv` 的 `mode` 和 `layout`。前者是用户的选择，后者是程序实际采用的分区。`native` 沿用 FFT 的分片，`rectangle` 把空间切成矩形区域，`columns` 允许在分界层内按列分工。
2. **格点段**。两边都用 `out_alllog 1` 保留所有进程的计时。在 `timers.csv` 中，对每个进程分别把 `Veff.contributeHR` 和 `LCAO_domain.dm2rho` 的累计秒数相加，再取这些和的最大值。两个外层调用已包含矩阵转换、势与密度交换和相关等待。嵌套的积分内核、不同进程的时间不能再加上去。该值用于估计最忙进程在这两段花的时间，不能精确重建每轮的并行关键路径。日志逐项保留 0.01 秒，缺少计时项时脚本报错。
3. **整次用时**。从 `mpirun` 启动到全部进程退出，包含初始化、建表和分区搜索、全部自洽、求力与文件输出。格点段已经包含在整次用时中。
4. **选择依据**。`partition-costs.csv` 里的 `delta` 是估算分数，单位不是秒。`partition-ranks.csv` 给出实际分区、交换次数和传输量。自动选择保留原分工时没有额外的网格交换，常规矩阵转换仍然执行。详见[算法与适用条件](../../../docs/developers_guide/cpu_scf.md#积分分区与进程间通信)。

[返回首页](../../../README.md) · [查看分项提交](../../../docs/developers_guide/cpu_optimization_review.md#格点优化的分项提交)
