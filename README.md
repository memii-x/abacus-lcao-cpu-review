# ABACUS LCAO 的 CPU 格点积分与公共计算内核

这里提供基于 ABACUS develop `ebc799131` 的完整可编译工程。保留上游源树、测试数据和用户入口，省略 GitHub Actions 工作流。新增的 CPU 优化可以直接用普通 `calculation scf` 触发。

**按模块看代码**　[24 个模块差异](docs/developers_guide/cpu_scf.md#逐模块审查)覆盖 FFT、格点与力、投影、双中心、密度与 XC、文件读写和静态极化等。审查分支按模块重排，完整工程请从 main 编译。本文计时只包含下列普通 SCF 输入实际执行的工作。LibRI 与 ILP64 未包括在这组优化中。

**先看格点**　[进入条件](source/source_esolver/esolver_ks_lcao.cpp) → [原子覆盖与重分区](source/source_hamilt/module_gint/gint_info.cpp) → [区域划分](source/source_hamilt/module_gint/grid_boxes.h) → [MPI 交换](source/source_hamilt/module_gint/divide_info.cpp) → [局部矩阵收缩](source/source_hamilt/module_gint/scalar_grid.cpp)。[适用范围、测试与计时](docs/developers_guide/cpu_scf.md)

### 复现 32 原子体相与二维材料的计时

[体相硅](tools/cpu_scf/bench32/si32)与[单层硅烯](tools/cpu_scf/bench32/sheet32)使用相同的 Si 赝势和轨道，共 416 个基函数。硅烯有约 21.8 Å 的真空层。两例均使用 4 个 k 点、80 条能带、40 Ry 截断能和 10⁻⁸ 自洽阈值，计算力并保留默认电荷存档。这组算例用于比较实现的耗时，未做材料参数收敛研究。

在装有 Git、C++ 编译器、CMake、Ninja、Open MPI、BLAS/LAPACK、ScaLAPACK、FFTW3、Libxc 和 Python 3 的 Linux 单节点上执行。请完整克隆以取得基线提交，输出目录须尚不存在。

```bash
git clone https://github.com/memii-x/abacus-lcao-cpu-review.git
cd abacus-lcao-cpu-review
BUILD_JOBS=4 bash tools/cpu_scf/bench32.sh ../cpu32
cat ../cpu32/results/summary.md
```

[测试脚本](tools/cpu_scf/bench32.sh)用相同编译选项构建[基线版](https://github.com/memii-x/abacus-lcao-cpu-review/tree/985dd60a2881f8fd6b14379b3621e82253828e0d)和当前版本。每个算例跑 5 种模式，第二轮倒序，共 20 次。脚本检查迭代次数、总能、力、电荷存档和实际执行路径，在 `results/` 下保留逐次数据 `runs.csv`、输入、日志、计时摘要和校验信息。成功时打印 `PASS 20 SCF runs`。已有两个可执行文件时可[跳过编译](tools/cpu_scf/bench32/README.md)。

**数值基线**　两版都包含[同一个球贝塞尔递推修正](https://github.com/memii-x/abacus-lcao-cpu-review/commit/985dd60a2881f8fd6b14379b3621e82253828e0d)，它解决了 GCC 11.4 高优化构建中观察到的高阶变换误差。基线版在完整上游源树上只增加这项修正和对应单测。

**样本结果**　下表为两轮平均秒数，倍率取基线版平均耗时除以全开平均耗时。格点列为局域势积分与密度重建之和，墙时从启动 MPI 到进程退出，包含初始化、全部自洽迭代、求力与写出。

| 体系 | 基线版格点 | 全开格点 | 格点加速 | 基线版墙时 | 全开墙时 | 整体加速 |
|---|---:|---:|---:|---:|---:|---:|
| 体相硅 | 6.185 | 5.355 | 1.15× | 12.611 | 11.559 | 1.09× |
| 单层硅烯 | 6.415 | 2.880 | 2.23× | 18.626 | 14.618 | 1.27× |

**分项比较**　以下以同一可执行文件的 `off` 为参照。表中各格依次给出格点耗时、整次墙时及对应加速比。

| 体系 | 模式 | 格点（秒） | 墙时（秒） | 格点加速 | 整体加速 |
|---|---|---:|---:|---:|---:|
| 体相硅 | `off` 关闭可选优化 | 6.075 | 12.424 | 1.00× | 1.00× |
| 体相硅 | `boxes` 保留原分区 | 6.060 | 12.553 | 1.00× | 0.99× |
| 体相硅 | `local` 局部矩阵 | 5.095 | 11.454 | 1.19× | 1.08× |
| 体相硅 | `on` 全开 | 5.355 | 11.559 | 1.13× | 1.07× |
| 单层硅烯 | `off` 关闭可选优化 | 6.340 | 18.829 | 1.00× | 1.00× |
| 单层硅烯 | `boxes` MPI 重分区 | 3.580 | 15.941 | 1.77× | 1.18× |
| 单层硅烯 | `local` 局部矩阵 | 5.030 | 17.835 | 1.26× | 1.06× |
| 单层硅烯 | `on` 全开 | 2.880 | 14.618 | 2.20× | 1.29× |

体相硅原来的四个进程都有积分任务。硅烯有两个进程只分到真空，重分区后四个进程共同承担积分。计入势导入、密度回传等外层工作后，全开相对基线版在两例分别加速 1.15× 和 2.20×。`local` 和 `boxes` 都优化了原子覆盖扫描，`on` 还请求其他内核，不能把各项墙时收益直接相加。两例的格点积分只占基线墙时的 49% 和 34%。详见[局域势、密度、求力和求解器用时](tools/cpu_scf/bench32/README.md#各项用时)。

体相的 `local` 比 `on` 少用 0.105 秒。只测了两轮，不能据此确定哪一项带来差异。硅烯的主要收益来自减少真空层导致的负载不均。体相若希望快速对照，建议同时测试 `local` 与 `on`。

参考环境为 Ryzen 7 9850X3D、WSL、4 MPI × 2 OpenMP、`kpar=2`。两轮短测仅反映这组输入和硬件。详见[复现条件与校验](tools/cpu_scf/bench32/README.md)和[20 次逐次计时](tools/cpu_scf/bench32/measured.csv)。

### 快速编译与小算例验证

在具备 C++ 编译器、CMake、Ninja、MPI、BLAS/LAPACK、ScaLAPACK、FFTW3、Libxc 和 Python 3 的 Linux 环境，从仓库根目录执行。测试输入、赝势和轨道都来自本仓库。

**日常计算可按算例选择 MPI 进程数和 OpenMP 线程数。** 下面的回归测试在单节点上验证，脚本固定启动 4 个 MPI 进程，按这 4 个进程检查网格分配和数据交换。每个进程默认用 2 个线程，可通过 `OMP_NUM_THREADS` 调整。

```bash
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-cpu
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-cpu
```

测试使用空的新目录，成功时输出 `PASS` 和 `PASS extended checks`。若有基线版可执行文件，将它的路径作为 `check.sh` 第三个参数，即可加跑独立基线。Libxc 不在默认搜索路径时，给编译命令追加 `-DLibxc_DIR=/path/to/Libxc`。

日常入口和 INPUT 不变。请在启动 MPI 前统一设置环境变量。可选优化默认关闭。数值及文件完整性修正始终生效，`off` 与单独编译的基线有区别。`ABACUS_CPU_SCF=local` 测局部轨道缓存，`boxes` 测积分重分区，`on` 同时请求两者和附加 CPU 内核。按日志核对实际触发。小样本验证数值与执行路径，不能由此保证整体加速。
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
