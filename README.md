# ABACUS LCAO 公共模块的 CPU 优化

本仓库整理了 ABACUS LCAO 公共模块的 CPU 优化，主要涉及实空间格点积分、FFT、矩阵运算和文件读写。

这些优化最初针对原子数较少、k 点采样较密的实时 TDDFT 计算。仓库按模块列出代码差异，并提供常规 SCF 对照算例，便于开发者核对数值结果、比较计算耗时，评估哪些改动适合合入 ABACUS 主线。

代码基于 ABACUS `develop` 分支的 `ebc799131`。[main 分支](https://github.com/memii-x/abacus-lcao-cpu-review)提供完整的可编译工程。[审阅分支](https://github.com/memii-x/abacus-lcao-cpu-review/commits/review/cpu-by-module)将改动拆分为 24 个主题，相关提交及后续修正见[模块索引](docs/developers_guide/cpu_scf.md#逐模块审查)。

<a id="用自己的算例"></a>

## 启用方式

可选优化默认关闭。使用现有算例时无需修改 `INPUT`，在提交脚本中启动 MPI 前设置以下环境变量即可。

```bash
export ABACUS_CPU_SCF=on
```

<a id="建议先看格点积分"></a>

## 实空间格点积分

### [轨道值复用](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81)（`local`）

当原子位置和积分网格保持不变时，程序缓存原子轨道在格点上的取值，供后续自洽迭代中的密度重建和局域势积分复用。电子密度和局域势仍逐轮更新。

### [MPI 积分负载均衡](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4178e176813a820f4112b7c375fa1a8bb0bb8f5a)（`boxes`）

程序根据各网格块内的轨道数估算积分工作量，在保留 FFT 网格分区的前提下调整各进程负责的积分区域。

以单层硅烯为例，原分区将网格点均分给 4 个 MPI 进程，其中 2 个进程仅覆盖真空区域。重新分区后，4 个进程均参与积分。体相硅的积分负载已较均衡，因此保留原分区。

将 `ABACUS_CPU_SCF` 设为 `local` 或 `boxes` 可分别测试上述两项优化。

<a id="普通-scf-实测"></a>
<a id="分项比较"></a>

## 常规 SCF 性能对照

以下数据为 WSL 环境下两轮测试的平均用时。两版均使用 4 个 MPI 进程，每进程 2 个 OpenMP 线程，`kpar=2`。箭头两侧依次为基线版和优化版（`on`）的用时。

| 32 原子算例 | 格点积分用时 | 格点加速 | 整次用时 | 整体加速 |
|---|---:|---:|---:|---:|
| 体相硅 | 5.970 → 4.965 秒 | 1.20× | 12.144 → 10.923 秒 | 1.11× |
| 单层硅烯 | 6.225 → 2.690 秒 | 2.31× | 17.991 → 13.760 秒 | 1.31× |

格点积分用时为密度重建和局域势积分的累计用时。整次计算从 MPI 启动计至进程退出，还包括初始化、对角化、求力和文件读写。以单层硅烯为例，格点积分占基线版总用时的约 35%。优化后，该环节耗时减少约 3.5 秒，整次计算耗时减少约 4.2 秒。

两版采用相同的对角化算法，自洽迭代次数保持一致。体相硅均为 13 轮，单层硅烯均为 19 轮。上述结果仅反映这两个 SCF 算例的性能，实时 TDDFT 的传播效率需单独评估。

<a id="复现-32-原子体相与二维材料的计时"></a>
<a id="快速编译与小算例验证"></a>

## 测试方法

在已安装[编译依赖](tools/cpu_scf/bench32/README.md#运行)的 Linux 单节点上执行以下命令。脚本从 Git 历史中提取[基线版](https://github.com/memii-x/abacus-lcao-cpu-review/commit/985dd60a2881f8fd6b14379b3621e82253828e0d)，在新目录 `../cpu32` 中分别编译两个版本，核对总能、力和电荷。

```bash
git clone https://github.com/memii-x/abacus-lcao-cpu-review.git
cd abacus-lcao-cpu-review
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
cat ../cpu32/results/summary.md
```

测试脚本采用固定的并行布局，便于复现。实际计算可根据体系规模和硬件配置调整进程数与线程数。小规模验证可使用 [Si 和 CO 算例](docs/developers_guide/cpu_scf.md#快速编译与小算例验证)。

[分项计时](tools/cpu_scf/bench32/README.md#各项用时) · [20 次运行记录](tools/cpu_scf/bench32/measured.csv) · [运行日志说明](docs/developers_guide/cpu_scf.md#优化选项与运行日志)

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
