# CPU 格点积分审查与复现

## 1. 最短复现路径

见[仓库首页](../../README.md)和 [tools/cpu_scf](../../tools/cpu_scf)。回归脚本固定使用 4 个 MPI 进程，逐一检查进程 0–3 的日志。每个进程的 OpenMP 线程数由 `OMP_NUM_THREADS` 指定，默认 2。脚本把 OpenBLAS 和 MKL 的线程数设为 1，保留外层网格并行。脚本不修改源算例，不接管作业调度。工作目录已存在时停止，以免混入旧结果。

测试其他布局时，直接在自己的算例目录里按常规方式启动 ABACUS。4、8、16 等进程数都能参与积分重分区的选择，实际是否启用还取决于网格层数、数据分布和预估收益。若使用 6 个进程，程序保留原 FFT 分区，仍可按条件使用局部轨道缓存。单节点 4 进程是本页的实测配置，多节点性能尚未验证。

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

1. [普通 SCF 入口](../../source/source_esolver/esolver_ks_lcao.cpp)在邻接和格点初始化后、发布 GintInfo 前判断。标量、非 Gamma-only、CPU、双精度、单 FFT 池、无应力、无 EXX、无动能密度和特殊读者才进入。原生 LCAO 的 kpar 只控制对角化，归一化后 INPUT.info 的 kpar 可能为 1。看 [parakSolve](../../source/source_hsolver/hsolver_lcao.cpp) 实际输出的 `CPU_DIAG`。每个进程报告对角化池和局部 k 数。此实现不依赖 TD k 点所有权。
2. [格点准备](../../source/source_hamilt/module_gint/gint_info.cpp)在原分区按真实周期像求各块轨道数，代价取轨道数平方。同类原子并行搜索，按原序汇合。首次命中即可结束[覆盖扫描](../../source/source_hamilt/module_gint/big_grid.cpp)。[区域划分](../../source/source_hamilt/module_gint/grid_boxes.h)以三维前缀和估价，裁掉空的外层 z 块，平衡最重区域并尽量保留本地数据。要求进程数为不小于 2 的二次幂、FFT 分片与世界进程编号及格点范围匹配、估算峰值至少降低 15%。重建后逐块核对全局轨道宽度，失败恢复原分区。参考 `CPU_GRID_BOX active` 和 `old_work/new_work`，后二者是估算工作量。
3. [MPI 传输](../../source/source_hamilt/module_gint/divide_info.cpp)按两个布局的交集、以异或伙伴顺序交换。势和力读取积分区的局部势，电荷将每个积分区的增量加回 FFT 空间。三条路径在[同一接口](../../source/source_hamilt/module_gint/gint_interface.cpp)处理。可从 `CPU_GRID_EXCHANGE` 读取次数和本进程数据，`CPU_GRID_FORCE mapped=1` 只表示力使用已映射势，导数积分仍用上游算法。
4. [局部矩阵内核](../../source/source_hamilt/module_gint/scalar_grid.cpp)缓存每块实空间轨道、索引及有效行区间，保留周期像。自块调用对称 BLAS，非对角沿局部像顺序以两倍系数更新密度。局部势按物理原子上三角计算，保留同一原子的正负平移，用线程私有块归并。缓存不包含电子态和跨几何历史。匹配有序矩阵布局后才使用。主要缓存和工作区估算超过每进程 512 MiB、无有效点、分配失败或布局不匹配时回到原收缩，已生效的 MPI 映射保持有效。检查 `CPU_GRID_CALL` 的 density 和 potential，不能把仅创建计划视为执行。
5. 额外内核分别在[FFT](../../source/source_base/module_fft/fft_cpu.cpp)、[双中心积分](../../source/source_basis/module_nao/two_center_integrator.cpp)、[标量非局域投影](../../source/source_lcao/module_operator_lcao/nonlocal.cpp)及[位置算符建表](../../source/source_io/module_hs/pos_op_basis.cpp)。查看 `CPU_FFT executing=lines`、`CPU_TWO_CENTER`、`CPU_PROJECTORS`、`CPU_POSITION radial_tasks`。FFT 按独立变换分批，原地、对齐、线程和长度条件不满足时保留原计划。双中心积分复用相同位移与径向壳层，二阶导数保留全和。非局域矩阵按中心打包，力分支仅支持无应力的实数标量投影。位置表通过 out_mat_r 触发。辅助内核按各自条件独立启用，网格回退不代表其他内核关闭。只在这里列出的普通 SCF 条件下验证过。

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

未移植专用自旋矩阵路径、JIT/混合精度面板、专用力梯度内核与 TD 私有研究代码。没有验证非共线、应力、混合泛函、GPU、多节点、其他 BLAS 或生产规模。普通计算请在不设置环境变量的情况下启动。
