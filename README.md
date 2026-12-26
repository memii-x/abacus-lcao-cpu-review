# ABACUS LCAO 公共模块的 CPU 优化

我平时用 ABACUS 做实时 TDDFT，算的体系通常不超过 30 个原子，但 k 点采样比较密。一条轨迹往往要算几千步，每步都要重建密度、计算局域势矩阵。

为了缩短传播时间，我对格点积分、FFT、矩阵运算和文件读写做了一些优化。这个仓库收录了其中普通 LCAO 计算也能用的部分。欢迎大家用自己的 SCF 算例试一试，一起看看哪些改动适合合入 ABACUS。

[按模块看代码改动](docs/developers_guide/cpu_scf.md#逐模块审查) · [复现下面的结果](#复现-32-原子体相与二维材料的计时) · [用自己的算例](#用自己的算例)

<a id="建议先看格点积分"></a>

## 同样是 32 个硅原子，为什么硅烯提速更多？

这两个算例都用 4 个 MPI 进程。算体相硅时，每个进程负责的区域都有原子轨道分布。算单层硅烯时，虽然每个进程分到的网格点一样多，但其中两个进程只分到了真空。这样一来，格点积分就全落在了另外两个进程上。

[重新分配积分任务](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4178e176813a820f4112b7c375fa1a8bb0bb8f5a)时，程序根据每块网格上的轨道数估算工作量，FFT 仍按原来的方式划分。这样，硅烯用上了全部 4 个进程，体相硅则保留了原来的分区。

另一处改动是[复用格点上的轨道值](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81)。每轮自洽都要更新密度和局域势，但只要原子位置和网格不变，轨道值就可以算一次，留给后续各轮使用。两个算例都用到了这项优化。

<a id="分项比较"></a>

## 普通 SCF 实测

下表对比基线版和开启优化后的用时。测试在 WSL 上进行，使用 4 个 MPI 进程，每进程 2 个 OpenMP 线程，`kpar=2`，取两轮平均。

| 算例 | 格点积分用时 | 格点加速 | 整次计算用时 | 整体加速 |
|---|---:|---:|---:|---:|
| 体相硅 | 5.970 → 4.965 秒 | 1.20× | 12.144 → 10.923 秒 | 1.11× |
| 单层硅烯 | 6.225 → 2.690 秒 | 2.31× | 17.991 → 13.760 秒 | 1.31× |

以硅烯为例，优化前整次计算约 18 秒，其中约 6 秒用来重建密度和计算局域势矩阵。这两项合起来省了约 3.5 秒。整次计算还包括对角化、求力和文件读写，所以整体加速比要小一些。

两版沿用同一套对角化算法。优化前后，体相硅都用了 13 轮自洽，硅烯都用了 19 轮。上表只比较普通 SCF。长时间 TD 传播还可能跨步复用部分数据，需要单独计时。

[测试条件和分项计时](tools/cpu_scf/bench32/README.md#各项用时) · [20 次运行的记录](tools/cpu_scf/bench32/measured.csv)

<a id="复现-32-原子体相与二维材料的计时"></a>

## 怎么复现这两组结果？

仓库基于较早的 ABACUS develop（`ebc799131`），可以直接编译。在装好[编译依赖](tools/cpu_scf/bench32/README.md#运行)的 Linux 单节点上，下面的脚本会编译两个版本、跑完两个算例，并核对总能、力和电荷。脚本会新建 `../cpu32`，如果同名目录已经存在，请换一个名字。

```bash
git clone https://github.com/memii-x/abacus-lcao-cpu-review.git
cd abacus-lcao-cpu-review
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
cat ../cpu32/results/summary.md
```

复测脚本固定了进程和线程数，日常计算可以自己选。

<a id="快速编译与小算例验证"></a>

只想确认程序能否跑通，可以先试 [Si 和 CO 小算例](docs/developers_guide/cpu_scf.md#快速编译与小算例验证)。

## 用自己的算例

可选优化默认关闭。如果已经编译好本仓库的程序，只需在提交脚本启动 MPI 前加上这一行。原来的 `INPUT` 可以照用。

```bash
export ABACUS_CPU_SCF=on
```

想看某个算例是否重新分配了积分任务、有没有复用轨道值，可以对照[运行日志说明](docs/developers_guide/cpu_scf.md#怎样看出程序用了哪项优化)。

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
