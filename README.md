# ABACUS LCAO 的 CPU 格点积分与公共计算内核

这批优化最初是为了加快中小体系在密集 k 点采样下的实时 TDDFT 传播。本仓库将其中可独立使用的公共模块移植到较早的 ABACUS develop（`ebc799131`），方便用普通 LCAO SCF 检查代码、核对数值和比较耗时。对角化算法沿用原版。

[按模块审阅代码](docs/developers_guide/cpu_scf.md#逐模块审查) · [复现计时](#复现-32-原子体相与二维材料的计时) · [快速编译与验证](#快速编译与小算例验证) · [查看逐次结果](tools/cpu_scf/bench32/measured.csv)

## 建议先看格点积分

- **[局部矩阵计算与轨道缓存](https://github.com/memii-x/abacus-lcao-cpu-review/commit/99005d97663fb21135fba62e75f041284768bb81)**　原子位置和网格不变时，密度重建和局域势积分可以复用格点上的轨道值和索引，减少重复计算。
- **[积分分区与 MPI 交换](https://github.com/memii-x/abacus-lcao-cpu-review/commit/4178e176813a820f4112b7c375fa1a8bb0bb8f5a)**　按每个网格块上的轨道数估算积分工作量。保留 FFT 分区，只在预计能改善负载均衡时重新分配积分任务。[分块成本相同时保留原块](https://github.com/memii-x/abacus-lcao-cpu-review/commit/92cb98d2b14098ce684a1c84511ab4912c6da2b8)。

两项可以分别启用。体相硅保留了原分区，也用到了轨道缓存。单层硅烯原先有两个进程只分到真空，调整后四个进程都参与积分。

**源码入口**　[启用条件](source/source_esolver/esolver_ks_lcao.cpp) → [原子覆盖与重分区](source/source_hamilt/module_gint/gint_info.cpp) → [区域划分](source/source_hamilt/module_gint/grid_boxes.h) → [MPI 交换](source/source_hamilt/module_gint/divide_info.cpp) → [局部矩阵收缩](source/source_hamilt/module_gint/scalar_grid.cpp)

[24 个模块及后续修正](docs/developers_guide/cpu_scf.md#逐模块审查)按提交列出，另含 FFT、力、投影、双中心积分、密度与交换关联、文件读写和静态极化等。各提交便于单独审阅，编译请用 `main` 上的完整工程。仓库保留上游源树、测试数据和用户入口，省略 GitHub Actions 工作流。本次优化范围不含 LibRI 和 ILP64。

## 普通 SCF 实测

下表给出两个 32 原子算例从独立基线到全开模式的变化，取正反序两轮平均。格点用时为密度重建和局域势积分之和。整次用时从启动 MPI 到进程退出，包含初始化、自洽迭代、对角化、求力与写出。

| 体系 | 格点用时（秒） | 格点加速 | 整次用时（秒） | 整体加速 | 自洽轮数 |
|---|---:|---:|---:|---:|---:|
| 体相硅 | 5.970 → 4.965 | 1.20× | 12.144 → 10.923 | 1.11× | 均为 13 |
| 单层硅烯 | 6.225 → 2.690 | 2.31× | 17.991 → 13.760 | 1.31× | 均为 19 |

普通 SCF 的整体收益取决于各环节的耗时占比和进程间的负载分布。长时间 TD 演化若能跨步复用数据，还可分摊前期准备开销。上表只衡量这两组静态 SCF，不能据此推算 TD 传播速度。

参考环境为 Ryzen 7 9850X3D、WSL、4 MPI × 2 OpenMP、`kpar=2`。这是复测布局，日常计算可另选。详见[复现条件与校验](tools/cpu_scf/bench32/README.md)和[20 次逐次计时](tools/cpu_scf/bench32/measured.csv)。

## 复现 32 原子体相与二维材料的计时

[体相硅](tools/cpu_scf/bench32/si32)与[单层硅烯](tools/cpu_scf/bench32/sheet32)使用相同的 Si 赝势和轨道，共 416 个基函数。硅烯有约 21.8 Å 的真空层。两例均使用 4 个 k 点、80 条能带、40 Ry 截断能和 10⁻⁸ 自洽阈值，计算力并保留默认电荷存档。这组算例用于比较实现的耗时，未做材料参数收敛研究。

在装有 Git、C++ 编译器、CMake、Ninja、Open MPI、BLAS/LAPACK、ScaLAPACK、FFTW3、Libxc 和 Python 3 的 Linux 单节点上执行。以下命令完整克隆仓库并切换到上表的测试版本。输出目录须尚不存在。

```bash
git clone https://github.com/memii-x/abacus-lcao-cpu-review.git
cd abacus-lcao-cpu-review
git checkout --detach d05d06e0539dfa72f36da76043ce93d452f9c81c
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
cat ../cpu32/results/summary.md
```

[测试脚本](tools/cpu_scf/bench32.sh)用相同编译选项构建[基线版](https://github.com/memii-x/abacus-lcao-cpu-review/tree/985dd60a2881f8fd6b14379b3621e82253828e0d)和当前版本。每个算例跑 5 种模式，第二轮倒序，共 20 次。脚本检查迭代次数、总能、力、电荷存档和实际执行路径，在 `results/` 下保留逐次数据 `runs.csv`、输入、日志、计时摘要和校验信息。成功时打印 `PASS 20 SCF runs`。已有两个可执行文件时可[跳过编译](tools/cpu_scf/bench32/README.md)。

**数值基线**　两版都包含[同一个球贝塞尔递推修正](https://github.com/memii-x/abacus-lcao-cpu-review/commit/985dd60a2881f8fd6b14379b3621e82253828e0d)，它解决了 GCC 11.4 高优化构建中观察到的高阶变换误差。基线版在完整上游源树上只增加这项修正和对应单测。

### 分项比较

下表改用同一可执行文件关闭可选优化（`off`）时的耗时作为参照。数值和文件完整性修正始终生效，因此 `off` 与上表单独编译的基线有区别。

| 体系 | 模式 | 格点（秒） | 墙时（秒） | 格点加速 | 整体加速 |
|---|---|---:|---:|---:|---:|
| 体相硅 | `off` 关闭可选优化 | 6.115 | 12.304 | 1.00× | 1.00× |
| 体相硅 | `boxes` 保留原分区 | 5.915 | 11.994 | 1.03× | 1.03× |
| 体相硅 | `local` 局部矩阵 | 4.985 | 11.191 | 1.23× | 1.10× |
| 体相硅 | `on` 全开 | 4.965 | 10.923 | 1.23× | 1.13× |
| 单层硅烯 | `off` 关闭可选优化 | 6.095 | 18.012 | 1.00× | 1.00× |
| 单层硅烯 | `boxes` MPI 重分区 | 3.525 | 15.567 | 1.73× | 1.16× |
| 单层硅烯 | `local` 局部矩阵 | 4.780 | 16.946 | 1.28× | 1.06× |
| 单层硅烯 | `on` 全开 | 2.690 | 13.760 | 2.27× | 1.31× |

**体相硅**　四个进程原本都有积分任务，全开后仍保留原分区。旧版的自动分块曾因浮点舍入把理论成本相同的 `5×3×3` 换成 `3×3×5`，增加了实际矩阵收缩的行数。现在成本打平时保留原块。两轮全开分别比 `local` 少用 0.329 和 0.208 秒，两项格点计时平均只差 0.020 秒。不能把全部墙时差归给分块。

**单层硅烯**　全开时自动分块从 `5×5×3` 调整到 `4×4×5`。与独立基线相比，计入势导入、密度回传等工作的外层在体相和单层分别加速 1.21× 和 2.24×。`local` 与 `boxes` 共用原子覆盖优化，`on` 还启用其他内核，各项收益不能直接相加。详见[分项用时与命中检查](tools/cpu_scf/bench32/README.md#各项用时)。

## 快速编译与小算例验证

在具备 C++ 编译器、CMake、Ninja、MPI、BLAS/LAPACK、ScaLAPACK、FFTW3、Libxc 和 Python 3 的 Linux 环境，从仓库根目录执行。测试输入、赝势和轨道都来自本仓库。

回归脚本固定启动 4 个 MPI 进程，逐进程检查网格分配和数据交换。每个进程默认用 2 个线程，可通过 `OMP_NUM_THREADS` 调整。

```bash
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-cpu
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-cpu
```

测试使用空的新目录，成功时输出 `PASS` 和 `PASS extended checks`。若有基线版可执行文件，将它的路径作为 `check.sh` 第三个参数，即可加跑独立基线。Libxc 不在默认搜索路径时，给编译命令追加 `-DLibxc_DIR=/path/to/Libxc`。

### 用自己的算例

日常入口和 INPUT 不变，可直接使用 `calculation scf`。可选优化默认关闭。要启用，请在启动 MPI 前统一设置环境变量。

```bash
export ABACUS_CPU_SCF=on
```

单独测试轨道缓存可选 `local`，单独测试积分重分区可选 `boxes`。`on` 同时请求两者和其他 CPU 优化。实际启用情况可按[日志说明](docs/developers_guide/cpu_scf.md#2-积分网格和-k-点如何分工)核对。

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
