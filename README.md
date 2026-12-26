# TD10 · LCAO CPU 公共模块初审

这批改动主要为小原胞、密 k 点的实时 TDDFT 开发。想请大家先看两件事：哪些实现适合放进公共模块，以及需要哪些普通 SCF、求力和较大体系的对照。**整套 TD 的加速不能直接当作单个内核的收益。**

[查看本批全部差异](https://github.com/memii-x/abacus-td10-review/compare/upstream-base...main) · [原始官方基线](https://github.com/deepmodeling/abacus-develop/tree/ebc79913134f314888b44c78e27edcac4555b5b4) · [核查时的 develop](https://github.com/deepmodeling/abacus-develop/tree/f99a04abcce3ed104a930171b74e3ef661d090c2)

## 从格点积分看起

1. **原子与网格的覆盖判断**　[BigGrid::is_atom_on_bgrid](source/source_hamilt/module_gint/big_grid.cpp#L104)。原来先生成一整块相对坐标，再逐点查截断半径。改成逐点生成，首次命中就返回。保留原来的距离算法和边界比较，省掉临时数组。这一处可与 MPI 改动分开讨论。
2. **局部矩阵乘**　[PauliPanel::pack](source/source_hamilt/module_gint/pauli_panel.cpp#L303) 整理轨道值，[density](source/source_hamilt/module_gint/pauli_panel.cpp#L337) 和 [potential](source/source_hamilt/module_gint/pauli_panel.cpp#L412) 用它们计算密度与势。部分函数针对特定轨道数优化，建议比较不同轨道宽度下打包成本和复用次数。
3. **MPI 负载均衡**　[布局入口](source/source_hamilt/module_gint/gint_info.cpp#L118) → [区域切分](source/source_hamilt/module_gint/grid_boxes.h#L52) → [数据交换](source/source_hamilt/module_gint/divide_info.cpp#L204)。FFT 保持原来的 z 分层。每块有 w 个局域轨道时，用 w² 估算积分工作量，把负载重的区域分给多个进程。势从 FFT 分区送往积分分区，密度再传回。需要比较最慢进程节省的时间和新增的搬运、重建及内存成本。

[真空层切分测试](source/source_hamilt/module_gint/test/test_gint_common.cpp#L206)只检查模拟负载的分区。现有 TD 调用受 CPU 双精度、非 Gamma-only、进程池大小为 2 的幂、并行分组等条件限制。若考虑向通用路径移植，建议先在含真空层和均匀体相各测一组，核对密度、矩阵、能量和力，再比较相同布局下的模块时间及总墙时。

## 和官方目前的差别

- 格点积分已有大网格块筛选。这里主要看减少临时分配、细网格与局部矩阵计算，以及积分区和 FFT 分区解耦。
- 官方 [RI 磁分量复用](https://github.com/deepmodeling/abacus-develop/pull/8256) 与这里的 [TwoCenterIntegrator](source/source_basis/module_nao/two_center_integrator.cpp) 都利用重复项，调用位置不同。需要判断能否共享已有实现。
- 官方已有 [RI 批量建表](https://github.com/deepmodeling/abacus-develop/pull/8279) 与[节点内共享](https://github.com/deepmodeling/abacus-develop/pull/8444)。这里在 [位置算符建表](source/source_io/module_hs/pos_op_basis.cpp#L317) 合并同类径向积分。值得比较直接复用官方 RI 内核和当前批处理的代价。
- 复数波函数批量写出和 SOC 精确交换块重构已有官方同目标优化，本批未列入。

## 阅读范围

`upstream-base` 对应原开发分支和官方的共同祖先 `ebc799131`，`main` 对应 TD10 版本 `af6f10319` 的选定文件。以下保留原目录和源码内容，分组只供阅读。对照官方 `f99a04abc` 的说明不表示已完成移植。

这是供讨论的**源码选集**，未包含完整构建依赖、TD 求解器与研究分支。代码中的部分接口仍由 TD 启用。建议先看差异，再为选中的改动单独移植和测试。

```sh
git diff origin/upstream-base..origin/main -- source/source_hamilt/module_gint
```

### Gint · 原子与网格块的覆盖判断

| TD10 文件 | 原开发基线 |
|---|---|
| [big_grid.cpp](source/source_hamilt/module_gint/big_grid.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/big_grid.cpp) |
| [big_grid.h](source/source_hamilt/module_gint/big_grid.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/big_grid.h)（未改动） |
| [gint_atom.cpp](source/source_hamilt/module_gint/gint_atom.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/gint_atom.cpp) |
| [gint_atom.h](source/source_hamilt/module_gint/gint_atom.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/gint_atom.h) |

### Gint · 积分区域与 FFT 布局之间的映射

| TD10 文件 | 原开发基线 |
|---|---|
| [gint_info.cpp](source/source_hamilt/module_gint/gint_info.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/gint_info.cpp) |
| [gint_info.h](source/source_hamilt/module_gint/gint_info.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/gint_info.h) |
| [grid_boxes.h](source/source_hamilt/module_gint/grid_boxes.h) | 新增文件 |
| [divide_info.cpp](source/source_hamilt/module_gint/divide_info.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/divide_info.cpp) |
| [divide_info.h](source/source_hamilt/module_gint/divide_info.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/divide_info.h) |
| [test_gint_common.cpp](source/source_hamilt/module_gint/test/test_gint_common.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/test/test_gint_common.cpp) |

### Gint · 局部轨道和小矩阵计算

| TD10 文件 | 原开发基线 |
|---|---|
| [panel_support.h](source/source_hamilt/module_gint/panel_support.h) | 新增文件 |
| [pauli_panel.cpp](source/source_hamilt/module_gint/pauli_panel.cpp) | 新增文件 |
| [pauli_panel.h](source/source_hamilt/module_gint/pauli_panel.h) | 新增文件 |
| [phi_operator.cpp](source/source_hamilt/module_gint/phi_operator.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/phi_operator.cpp) |
| [phi_operator.h](source/source_hamilt/module_gint/phi_operator.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_hamilt/module_gint/phi_operator.h) |
| [test_pauli_panel.cpp](source/source_hamilt/module_gint/test/test_pauli_panel.cpp) | 新增文件 |

### NAO · 双中心积分插值

| TD10 文件 | 原开发基线 |
|---|---|
| [two_center_integrator.cpp](source/source_basis/module_nao/two_center_integrator.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_basis/module_nao/two_center_integrator.cpp) |
| [two_center_integrator.h](source/source_basis/module_nao/two_center_integrator.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_basis/module_nao/two_center_integrator.h)（未改动） |
| [two_center_integ_test.cpp](source/source_basis/module_nao/test/two_center_integ_test.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_basis/module_nao/test/two_center_integ_test.cpp) |

### 位置算符 · 径向积分建表

| TD10 文件 | 原开发基线 |
|---|---|
| [pos_op_basis.cpp](source/source_io/module_hs/pos_op_basis.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_io/module_hs/pos_op_basis.cpp) |
| [pos_op_basis.h](source/source_io/module_hs/pos_op_basis.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_io/module_hs/pos_op_basis.h) |
| [center2orb.cpp](source/source_lcao/center2orb.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/center2orb.cpp) |
| [center2orb.h](source/source_lcao/center2orb.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/center2orb.h) |
| [center2orb_orb11.cpp](source/source_lcao/center2orb_orb11.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/center2orb_orb11.cpp) |
| [center2orb_orb11.h](source/source_lcao/center2orb_orb11.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/center2orb_orb11.h) |
| [center2orb_orb21.cpp](source/source_lcao/center2orb_orb21.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/center2orb_orb21.cpp) |
| [center2orb_orb21.h](source/source_lcao/center2orb_orb21.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/center2orb_orb21.h) |

### 赝势 · 非局域投影与力

| TD10 文件 | 原开发基线 |
|---|---|
| [nonlocal.cpp](source/source_lcao/module_operator_lcao/nonlocal.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/module_operator_lcao/nonlocal.cpp) |
| [nonlocal_fs.cpp](source/source_lcao/module_operator_lcao/nonlocal_fs.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_lcao/module_operator_lcao/nonlocal_fs.cpp) |
| [projector_blas.h](source/source_lcao/module_operator_lcao/projector_blas.h) | 新增文件 |
| [real_projectors.h](source/source_lcao/module_operator_lcao/real_projectors.h) | 新增文件 |
| [spin_projectors.cpp](source/source_lcao/module_operator_lcao/spin_projectors.cpp) | 新增文件 |
| [spin_projectors.h](source/source_lcao/module_operator_lcao/spin_projectors.h) | 新增文件 |
| [test_projector_blas.cpp](source/source_lcao/module_operator_lcao/test/test_projector_blas.cpp) | 新增文件 |

### FFT · 线程批处理与启动条件

| TD10 文件 | 原开发基线 |
|---|---|
| [fft_cpu.cpp](source/source_base/module_fft/fft_cpu.cpp) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_base/module_fft/fft_cpu.cpp) |
| [fft_cpu.h](source/source_base/module_fft/fft_cpu.h) | [原文件](https://github.com/memii-x/abacus-td10-review/blob/upstream-base/source/source_base/module_fft/fft_cpu.h) |
| [spatial_kernel_scope.h](source/source_base/spatial_kernel_scope.h) | 新增文件 |

源自 [ABACUS](https://github.com/deepmodeling/abacus-develop)，保留原项目 [LICENSE](LICENSE)。
