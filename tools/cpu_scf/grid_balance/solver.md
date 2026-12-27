# 减少 ScaLAPACK 重复对角化

[代码改动](https://github.com/memii-x/abacus-lcao-cpu-review/commit/b8374211ae10f2a8281ec0e76d450a4fb94c3d36) · [工作区管理](../../../docs/developers_guide/cpu_scf.md#逐-k-点复用对角化工作区需求) · [逐次记录](measured/solver.csv)

## 整次用时

[Si₅₆Ge₈](doped) 共 64 个原子，两个 k 点分别交给两个进程组。两版都打开 CPU 优化并保留原积分分工。仅更换求解器版本，整次从 MPI 启动计至退出，包含求力和电荷输出。

| 运行顺序 | 修复前 | 修复后 |
|---|---:|---:|
| 先旧版 | 7.13 秒 | 5.51 秒 |
| 先新版 | 7.10 秒 | 5.39 秒 |
| 平均 | **7.11 秒** | **5.45 秒** |

按未舍入用时计算，**平均节省 1.66 秒，整次耗时减少 23.4%**。四次均用 14 轮收敛，总能最大差为 1.09×10⁻¹¹ eV，192 个力分量在输出精度内一致。

## 时间省在哪里

原程序每轮都要为 Γ 点扩大工作区再算一次。修复后，首轮重试一次，后续 13 轮均一次完成。

| 14 轮累计，排除工作区查询 | 修复前 | 修复后 |
|---|---:|---:|
| Γ 点求解 | 28 次 | 15 次 |
| 另一个 k 点求解 | 14 次 | 14 次 |

扣除矩阵分发后，k 点并行求解段从 4.34 秒降到 2.68 秒，含同步与波函数收集。格点段从 1.02 秒变为 1.04 秒。[单独切换负载均衡](README.md#doped-solver)是另一组对照。

## 为什么能通用

程序按每个 k 点实际返回的需求扩容，成功后只记录额外列数。每轮仍求解当前矩阵。原本无需重试的算例没有这项收益。

本例的 [KPT](doped/KPT) 包含 Γ 点和另一个 k 点，均走复数求解。单组和实数求解也已接入，未单独测速。

<details>
<summary>测试环境、数值误差与计时口径</summary>

- 实验室 i5-14600K，WSL 2，GCC 13.3、Open MPI 4.1.6、OpenBLAS、ScaLAPACK，Release，x86-64-v3。4 个 MPI 进程，每进程 2 个线程，BLAS 单线程。
- [输入](doped/INPUT)采用标量 PBE，`kpar=2`，`gamma_only 0`，收敛阈值 10⁻⁸。矩阵阶数 872，198 条能带。复电荷系数最大差 1.73×10⁻¹⁷，末轮本征值最大差 1.81×10⁻¹³ eV。
- `solver.csv` 中的 `wall_s` 为整次用时，`k_rest_s` 为各进程 `parakSolve` 扣除 `distribute_hsk` 后的平均值，`grid_s` 为进程中最长的格点段。各项不能直接相加。
- 求解次数另行观测，原版四次、修复版一次，均不计入测速。另一组同步等待从 1.86 秒降至 0.36 秒，这段时间与 Γ 点求解重叠。

</details>

## 用同一个算例复现

从完整克隆的 `main` 根目录运行。需要 Linux 单节点、8 个可用逻辑 CPU、Open MPI、Python 3.8 以上和[编译依赖](../bench32/README.md#运行)。使用新目录。若 CPU 不支持 x86-64-v3，将 `flags=(...)` 改成 `flags=()`。

```bash
git worktree add --detach ../gvx-before 21ac3da45a25612d19c5f80669c691e3a6680314
git worktree add --detach ../gvx-after  b8374211ae10f2a8281ec0e76d450a4fb94c3d36
flags=(-DCMAKE_C_FLAGS=-march=x86-64-v3 -DCMAKE_CXX_FLAGS=-march=x86-64-v3)
BUILD_JOBS=4 bash tools/cpu_scf/build.sh --source ../gvx-before ../build-before "${flags[@]}"
BUILD_JOBS=4 bash tools/cpu_scf/build.sh --source ../gvx-after ../build-after "${flags[@]}"
python3 -B tools/cpu_scf/grid_balance/compare_solver.py ../solver-results \
  --binaries ../build-before/abacus_basic_para ../build-after/abacus_basic_para
cat ../solver-results/solver.csv
```

[对照脚本](compare_solver.py)按旧、新、新、旧的顺序运行，核对输入、绑核、积分分工、收敛轮数、能量、力和电荷。普通日志不记录底层重试次数。已有完整结果时，可用 `python3 -B tools/cpu_scf/grid_balance/compare_solver.py ../solver-results --report-only` 重新核对。
