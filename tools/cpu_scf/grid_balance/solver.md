# 减少 ScaLAPACK 重复对角化

[首页](../../../README.md) · [求解器提交](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b8374211ae10f2a8281ec0e76d450a4fb94c3d36) · [实现与适用范围](../../../docs/developers_guide/cpu_scf.md#逐-k-点复用对角化工作区需求) · [逐次记录](measured/solver.csv)

## 整次用时

[角区掺锗 Si₅₆Ge₈](doped) 有两个 k 点，分别交给两个进程组。原程序在每轮自洽中都要为 Γ 点扩容并重新求解。修复后只在第一轮扩容，后续各轮直接按已验证的空间需求准备。

| 同一输入，单位为秒 | 修复前 | 修复后 | 整体加速 |
|---|---:|---:|---:|
| 第一对，先跑修复前 | 7.126 | 5.509 | 1.294× |
| 第二对，先跑修复后 | 7.099 | 5.394 | 1.316× |
| 两次平均 | 7.112 | 5.451 | **1.305×** |

整次平均少用 1.661 秒，即 **23.36%**。用时从启动 MPI 到进程退出，包含初始化、自洽、求力和电荷存档。加速比用未舍入的平均用时之比计算。两对都使用 `ABACUS_CPU_SCF=on` 和 `ABACUS_CPU_GRID_BALANCE=auto`，实际均沿用原积分分工。[只切换负载均衡的复测](README.md#doped-solver)是另一组对照。

实验室 Intel Core i5-14600K，WSL 2，GCC 13.3、Open MPI 4.1.6、OpenBLAS、ScaLAPACK，Release，x86-64-v3。4 个 MPI 进程，每进程 2 个 OpenMP 线程，BLAS 单线程。`kpar=2`，标量 PBE，电子收敛阈值 10⁻⁸。矩阵阶数 872，计算 198 条能带。原版为 [21ac3da](https://github.com/memii-x/abacus-lcao-cpu-review/tree/21ac3da45a25612d19c5f80669c691e3a6680314) 的求解源码，修复版为 [b837421](https://github.com/memii-x/abacus-lcao-cpu-review/tree/b8374211ae10f2a8281ec0e76d450a4fb94c3d36)。

四次均用 14 轮收敛。两对的总能最大绝对差为 1.09×10⁻¹¹ eV，192 个力分量在输出精度内一致，91,623 个同序复电荷系数的最大绝对差为 1.73×10⁻¹⁷。各 k 点末轮本征值最大绝对差为 1.82×10⁻¹³ eV。

## 时间省在哪里

[逐次记录](measured/solver.csv)中，`k_rest_s` 是每个进程在 `parakSolve` 内扣除 `distribute_hsk` 后再对四个进程求平均，包含对角化、同步与波函数收集。两次平均从 4.344 秒降至 2.678 秒。格点段从 1.015 秒到 1.040 秒。两项计时口径不同，不能直接相加作为整次用时。

下表单独统计 ScaLAPACK 的调用。原版使用此前四次观测，修复版另观测一次，均未计入上面的测速。按每个 k 点计一次集体求解，排除仅查询工作区的调用。

| 14 轮累计 | 修复前 | 修复后 |
|---|---:|---:|
| Γ 点实际求解次数 | 28 | 15 |
| Γ 点因重正交工作区不足重试的次数 | 14 | 1 |
| (0.5, 0, 0) 实际求解次数 | 14 | 14 |
| 第二组在求解后全局同步处的平均累计时间 | 1.858 秒 | 0.363 秒 |

第一组重试时，第二组已经可以进入同步。这段等待与第一组的工作重叠，不能另外算成节时。

## 为什么能通用

[ScaLAPACK 的复数驱动](https://netlib.org/scalapack/explore-html/d7/dff/pzhegvx_8f_source.html#l00344)和[实数驱动](https://netlib.org/scalapack/explore-html/db/d5b/pdsygvx_8f_source.html#l00303)都需要为接近的本征值对应的本征向量预留重正交空间。原程序会在空间不足时调整预留量，但新一轮重新构造求解器时会丢掉该信息。

本次保留原来的首次分配。若库仅报告重正交工作区不足，程序根据返回的本征值簇范围扩容，求解成功后记录这个 k 点需要的额外列数。以后仍按当前矩阵重新查询基础工作区。需要更多空间可以继续增加。实数驱动在重试时也实际增加相应工作数组。只保存大小，其他 k 点不跟随扩容。每次新的自洽计算重新开始。

本次实测是多 k 点复数矩阵路径。单个 k 组和实数矩阵路径也接入了相同的空间管理逻辑，未用其他材料单独测速。原本一次就能求解成功的算例没有这部分重复工作可省。

## 用同一个算例复现

在新克隆的完整仓库根目录执行。依赖见[构建说明](../bench32/README.md#运行)。下列指令适用于支持 x86-64-v3 的 Linux 单节点。若处理器不支持，去掉两条 `-march` 选项，并保证两个版本的编译设置相同。

```bash
git worktree add --detach ../gvx-before 21ac3da45a25612d19c5f80669c691e3a6680314
flags=(-DCMAKE_C_FLAGS=-march=x86-64-v3 -DCMAKE_CXX_FLAGS=-march=x86-64-v3)
BUILD_JOBS=4 bash tools/cpu_scf/build.sh --source ../gvx-before ../build-before "${flags[@]}"
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-after "${flags[@]}"
python3 -B tools/cpu_scf/grid_balance/compare_solver.py ../solver-results \
  --binaries ../build-before/abacus_basic_para ../build-after/abacus_basic_para
cat ../solver-results/solver.csv
```

[对照脚本](compare_solver.py)复用两例测试的启动和读取逻辑，只运行角区掺锗。它按原版、新版、新版、原版的顺序执行，检查输入、绑核、实际分区、收敛轮数、能量、力及复电荷。输出目录须为新目录。已有原始日志时可执行 `python3 -B tools/cpu_scf/grid_balance/compare_solver.py ../solver-results --report-only` 重新核对。普通日志不记录底层每一次扩容重试。
