# 32 原子 LCAO 格点对照

从[仓库根目录](../../../README.md)执行。仅使用 Python 标准库。脚本按 Linux、Open MPI、单节点和八个可用逻辑 CPU 编写。保留默认的双精度标量路径，禁用应力与对称性约化。此处固定的进程分配用于复现这组对照，日常计算可以另选布局。

## 运行

```bash
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
```

文件夹 `../cpu32` 须尚不存在，父目录须存在。脚本在新目录建立本地基线副本，记录 `revisions.txt`，保存两份构建日志和二进制 SHA-256。可在末尾追加两个版本共用的 CMake 参数，例如 `-DLibxc_DIR=/path/to/Libxc`。有现成的两份可执行文件时，按优化版、独立基线、全新结果目录的顺序执行。

```bash
python3 -B tools/cpu_scf/bench32/run.py \
    ../build-cpu/abacus_basic_para ../build-base/abacus_basic_para ../cpu32-results
```

`run.py` 为每次运行复制 INPUT、KPT 和 STRU，将 [Si 赝势](../../../tests/PP_ORB/Si_ONCV_PBE-1.0.upf) 和 [DZP 轨道](../../../tests/PP_ORB/Si_gga_8au_100Ry_2s2p1d.orb) 放入对应的 `resources/`。完成后查看结果目录的 `summary.md`、`runs.csv` 和 `r1/si32/on/run.log` 等原始记录。失败时保留已生成的文件，请另选新目录重跑。

## 输入与资源

- [体相硅](si32)沿用 [P101](../../../tests/performance/P101_si32_lcao/STRU) 几何，k 网格 1×2×2。测试输入调整了截断能、采样、求力和应力等设置，请使用本目录的输入。
- [单层硅烯](sheet32)是 4×4 屈曲蜂窝模型，晶格常数取 3.86 Å，子晶格高度差取 0.44 Å，垂直周期 42 Bohr，层中心位于分数坐标 z=0.25。k 网格 2×2×1。
- 每次启动 4 个 MPI 进程，按当前允许的前 8 个逻辑 CPU 依次两两分配，每进程 2 个 OpenMP 线程，OpenBLAS 和 MKL 各限 1 线程。请在空闲节点运行。同一物理核心上的硬件线程与两个独立物理核心的性能不同。
- `base` 使用独立基线，其余四种模式使用同一优化版。第一轮按 base、local、on、boxes、off 执行，每种先体相后单层。第二轮倒序。每次均从原子电荷开始，单独写出电荷存档。

## 读表与校验

- `vl` 和 `rho` 取进程 0 日志的 `Gint.cal_gint_vl` 与 `Gint.cal_gint_rho`，两者之和为 `grid`。`outer` 取 `Veff.contributeHR` 与 `LCAO_domain.dm2rho` 之和，含格点两项和相关交换等工作。`force` 单列，`total` 是程序内部计时，`wall` 是外部墙时。各列有嵌套，不能相加。内部计时器以 0.01 秒打印，表中三位小数用于表示两次平均。
- `rebalance` 和 `cache` 是实际使用重分区和矩阵缓存的进程数。体相保持原分区。单层的 `local` 只有两个非空进程使用缓存，`on` 四个进程均使用。两例全开均实际执行 FFT 线分批、双中心筛选、非局域投影及其力分支。没有输出位置矩阵。格点求力仍沿用上游导数积分。
- 脚本要求同一算例所有模式均收敛、迭代次数相同、输入一致。对同轮基线检查总能差 ≤ 10⁻⁷ eV、最大力分量差 ≤ 10⁻⁶ eV/Å，并在晶格和全部 Miller 指标一致后检查最大复数电荷系数差 ≤ 10⁻⁸（存档单位）。还检查实际分区、势与密度交换次数、求力映射和缓存调用。程序不要求达到某个加速比。若硬件或构建导致执行路径改变，脚本会指出差异。

## 参考数据

[measured.csv](measured.csv) 是首页计时表使用的两轮记录。数值基线为 `985dd60a`，优化版为 `a2efda4a`。Ubuntu 22.04 WSL、GCC 11、Open MPI 4.1.2、OpenBLAS、ScaLAPACK、FFTW3、Libxc，Release 构建，C 和 C++ 均使用 `-march=x86-64-v3`。不同机器可使用默认编译选项，保持两个版本一致。参考机上逻辑 CPU 0 至 7 对应四个物理核心的八个硬件线程。

体相与单层各模式分别收敛于 13 轮和 19 轮。相对同轮基线最大总能差约 4.15e-10 eV，最大力分量差 1e-10 eV/Å（按打印精度），复数电荷系数最大差约 7.99e-15（存档单位）。

早期 [d2a9a8b 的记录](https://github.com/memii-x/abacus-lcao-cpu-review/tree/d2a9a8b2b34c881a0a7180711f299d08048e7b38/tools/cpu_scf/bench32) 使用未修正的两版程序。在 GCC 11.4、`-O3 -march=x86-64-v3` 的独立高斯函数检验中，两者的四阶球贝塞尔变换最大误差均约 0.12。修正后该误差降至 5×10⁻¹⁶ 以内。基准脚本与本表使用统一修正，不把修正本身计作加速。
