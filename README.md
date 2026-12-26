# 普通 LCAO 自洽计算的 CPU 格点积分优化

这里提供基于 ABACUS develop `ebc799131` 的完整可编译工程。保留上游源树、测试数据和用户入口，省略 GitHub Actions 工作流。新增的 CPU 优化可以直接用普通 `calculation scf` 触发。

**先看格点**　[进入条件](source/source_esolver/esolver_ks_lcao.cpp) → [原子覆盖与重分区](source/source_hamilt/module_gint/gint_info.cpp) → [区域划分](source/source_hamilt/module_gint/grid_boxes.h) → [MPI 交换](source/source_hamilt/module_gint/divide_info.cpp) → [局部矩阵收缩](source/source_hamilt/module_gint/scalar_grid.cpp)。[适用范围、测试与计时](docs/developers_guide/cpu_scf.md)

### 快速编译与验证

在具备 C++ 编译器、CMake、Ninja、MPI、BLAS/LAPACK、ScaLAPACK、FFTW3、Libxc 和 Python 3 的 Linux 环境，从仓库根目录执行。测试输入、赝势和轨道都来自本仓库。

**日常计算可按算例选择 MPI 进程数和 OpenMP 线程数。** 下面的回归测试在单节点上验证，脚本固定启动 4 个 MPI 进程，按这 4 个进程检查网格分配和数据交换。每个进程默认用 2 个线程，可通过 `OMP_NUM_THREADS` 调整。

```bash
BUILD_JOBS=4 bash tools/cpu_scf/build.sh ../build-cpu
OMP_NUM_THREADS=2 bash tools/cpu_scf/check.sh ../build-cpu/abacus_basic_para ../check-cpu
```

测试使用空的新目录，成功时输出 `PASS` 和 `PASS extended checks`。若有原版可执行文件，将它的路径作为 `check.sh` 第三个参数，即可加跑独立基线。Libxc 不在默认搜索路径时，给编译命令追加 `-DLibxc_DIR=/path/to/Libxc`。

日常入口和 INPUT 不变。请在启动 MPI 前统一设置环境变量。默认关闭，`ABACUS_CPU_SCF=local` 测局部轨道缓存，`boxes` 测积分重分区，`on` 同时请求两者和附加 CPU 内核。按日志核对实际触发。小样本验证数值与执行路径，不能由此保证整体加速。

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
