# 二维 MBE 精简实验

实验按 **SS（有斜率选择）** 与 **NSS（无斜率选择）** 分开，每个模型只展示三类结果：光滑初值的时间／空间阶收敛、固定步长随机初值粗化、三求解器效率比较。中央选择表为 [selected_suite.json](selected_suite.json)，原始与历史结果继续保存在同一个 `MBE/doc/2d_order1/results/data.mat`。

活动清单仅保留当前 62 个选定算例，均已有完成记录。旧实验退出活动清单，其 192 条历史原始记录仍完整保存在同一个 MAT 中。运行时只选择当前清单，历史记录只作归档，不会被隐式恢复为计算任务。

## 固定设置

| 项目 | SS | NSS |
|---|---:|---:|
| ADMM 罚因子 rho | 1 | 2 |
| 凸分裂参数 beta | 不使用 | 2 |
| 显式斜率系数 | 1 | 2 |
| 时间／空间精度求解器 | 普通 ADMM | 普通 ADMM |
| 粗化轨迹求解器 | ADMM-S | ADMM-S |
| 效率比较求解器 | ADMM、ADMM-S、PSD | ADMM、ADMM-S、PSD |

这里的 rho 是目前已测参数中选定的固定值，不是已证明的全局最优值。PSD 不使用 ADMM 罚因子，统计时显示 `N/A`。SS 当前四次势分裂不使用 beta，不能将未使用的配置值解释成 SS 参数实验。

## 1. 光滑初值：时间与空间阶

精度测试只使用普通 ADMM，采用光滑制造解检验误差与阶数，不混入随机粗化轨迹或不同求解器之间的解差。

- **时间阶**：SS 复用 `E1_time_semidiscrete_{20,40,80,160,320,640}`，固定 `128^2` 网格，用半离散制造源隔离时间误差。NSS 对应补算 `NSS_time_{20,40,80,160,320,640}`。
- **空间阶**：两模型各补算四个新编号 `SS_space_{16,32,64,128}`、`NSS_space_{16,32,64,128}`。新 `mms_space` 源按时间离散格式制造，用于隔离空间差分误差；选择表标记为 `time_discrete_manufactured`。

原 SS 的 `E1_space_*_dtdiv1/dtdiv2` 沿 `tau` 正比于 `h^2` 联合加密，属于混合空间／时间误差，继续保留于历史数据，不作为新的纯空间阶图表。当前不再列空间半步长对照为主展示项。

已有 SS 时间精度数据保留实际的 8 线程记录，不重新标为 16 线程效率实测；新计算与效率比较采用其实际配置的线程数。

## 2. 随机初值：固定步长与 epsilon 演化

粗化只采用一档固定物理时间步长 **tau=0.1**，统一计算至 **T=50**，使用 ADMM-S；本轮不展示小步长与大步长的成对比较。

共同设置为区域 `(0,12.8)^2`、网格 `256^2`、迁移率 `M=1`。两模型使用同一个已保存的随机初场：PCG64、种子 `20261027`、振幅 `0.001`，保留实际均值。分别取 `epsilon=0.03,0.05,0.1`，观察高度演化、原离散能量、粗糙度和 RMS 坡度，每个模型共 3 条目标轨迹。

`epsilon=0.03` 的轨迹直接复用：SS 为 `E7_eff_random_dt0p1_Search`，NSS 为 `NSS_random_dt0p1_Search_rho2`；两个已保存初场逐值相同。`epsilon=0.05,0.1` 在两模型下共补算 4 条轨迹，编号为 `{SS,NSS}_coarsening_eps{epsilon}_dt0p1`。每个模型的 rho/beta 在 epsilon 扫描中保持固定。

## 3. 三求解器效率：固定 rho/beta，变化网格与时间步

使用同一个光滑双频初值

`u0=0.1*(sin(3*x)*sin(2*y)+sin(5*x)*sin(5*y))`，

区域 `(0,2*pi)^2`、`epsilon=0.03`、`M=1`、终点 `T=1`。网格取 `64^2,128^2,256^2`，物理步长取 `tau=0.01,0.1`；三方法共用初场、空间离散、物理参数和原方程残差容差，统一使用 16 线程。

每个模型有 `3网格 × 2步长 × 3求解器 = 18` 条目标运行：

- SS：固定 rho=1，复用 `E7_eff_N{N}_dt{tau}_{ADMM,Search,PSD}`，18 条均已有完成记录。
- NSS：固定 beta=2、ADMM rho=2。六条 PSD 和四条 `256^2` ADMM/Search 可复用；`64^2,128^2` 上的两档步长、两种 ADMM 共补算 8 条。

汇总实际总耗时、求解内核耗时、平均／最大非线性迭代次数，以及第 2 个物理步的原方程残差全点拟合。拟合使用全部有限正残差点，包含有效的 `k=0`，保留 R² 与较差拟合状态。ADMM 另有自身原始／对偶残差验收，PSD 无这两个分裂变量。各批耗时为单次实测；FFT 次数不作为展示项目。

## 最终图表与重绘

默认重绘只输出每模型三份 PDF 与一份汇总 TXT：

```text
MBE/doc/2d_order1/results/
    data.mat
    SS/
        accuracy.pdf
        coarsening.pdf
        efficiency.pdf
        results.txt
    NSS/
        accuracy.pdf
        coarsening.pdf
        efficiency.pdf
        results.txt
```

在 VS Code 中选择 `MBE 2D: plot saved results`，或在 MATLAB R2026b 中只执行绘图：

```matlab
addpath('H:/phd/research/phase_filed/MBE/code/2d_order1/matlab');
plot_mbe_experiments('H:/phd/research/phase_filed/MBE/doc/2d_order1/results');
```

绘图只保留这一种 SS/NSS 展示，旧 E2/E3/E4/E6 全量模式和独立 rho 扫描入口已删除。原始历史数据仍保留在 MAT。独立 C++ 调试输出可使用 `matlab/plot_mbe_run.m`。

## 当前清单与运行

当前共有 **62 个唯一目标运行**，SS 与 NSS 各 31 个，全部完成。前轮由 36 个已有结果和以下 26 个补算结果组成，本次代码清理没有重新运行数值实验：

| 补算内容 | 数量 |
|---|---:|
| NSS 普通 ADMM 时间精度 | 6 |
| SS/NSS 普通 ADMM 的新空间精度 | 8 |
| SS/NSS 的 epsilon=0.05,0.1 固定步长粗化 | 4 |
| NSS rho=2 的 64²/128² ADMM/Search 效率 | 8 |

在 VS Code 中选择 `MBE 2D: run C++ experiments`，再选 `accuracy`、`efficiency`、`coarsening` 或 `all`；已完成且参数相同的配置直接复用，历史耗时和线程数不改写。图表由独立的 MATLAB R2026b 绘图任务生成。

`manifest.py` 只声明当前 62 项。驱动从 MAT 恢复工作目录时，会合并旧清单中的归档记录，打包时保留所有历史运行、字段和已有派生表；不会恢复旧的自适应参考加密、固定问题景观扫描或历史罚因子实验。`compact_results.py` 继续使用已有的完整 MAT 读写格式。
