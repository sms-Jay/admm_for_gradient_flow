# 三维 SS/NSS 实验

数值求解由 C++ `mbe3d` 完成，Python 只负责配置、固定随机输入和增量 MAT 打包；MATLAB 负责全部绘图与残差拟合。默认保留一个 `MBE/doc/3d_order1/results/data.mat`，以及 `SS`、`NSS` 的 PDF 和 `results.txt`。有粗化体数据时，另存 `coarsening_3d.pdf` 展示三维高度等值面。

## 正式清单

每模型 29 项，共 58 项：

| 类别 | 设置 | 求解器 |
|---|---|---|
| 时间阶 | `32^3`，`tau=1/20,1/40,1/80,1/160`，`T=1`，半离散制造源 | ADMM |
| 空间阶 | `N=8,16,24,32`，固定 `tau=0.01,T=1`，时间离散制造源 `mms_space` | ADMM |
| 随机粗化 | `(0,6.4)^3`、`64^3`、`tau=0.1,T=50`，`epsilon=0.1,0.15,0.2` | ADMM-S |
| 效率 | `N=16,24,32`、`tau=0.01,0.1`、`T=1`、`epsilon=0.1` | ADMM、ADMM-S、PSD |

精度实验区域为 `(0,2pi)^3`，制造解为 `cos(t)sin(x)sin(y)sin(z)`，`epsilon=sqrt(0.1)`。效率实验使用三维双频光滑初值。各组设置由 `manifest.py` 定义，`selected_suite.json` 为正式图表选择表。

SS 采用固定 `rho=1`，NSS 采用 `rho=2,beta=2`。这些 rho 只是沿用二维测试的候选，尚未证明是三维最优值。PSD 不使用 ADMM 罚因子。三种方法共用原方程残差容差，ADMM 另检查其原始／对偶分裂残差。

粗化初值在 `128^3` 基础网格上用 PCG64、种子 `20261027` 生成 `[-0.001,0.001]` 均匀随机数，然后周期三线性插值到 `64^3`。SS/NSS 及各 epsilon 共用同一场，保留实际均值；基础场随 MAT 保存，不会为每个工况重新独立抽样。

## 统一入口

用 VS Code 打开工作区根目录 `H:\phd\research\phase_filed`，在 **Terminal → Run Task** 中选择 `MBE 3D: run C++ experiments`，再依次选 `accuracy`、`efficiency`、`coarsening`。精度 16 组、效率 36 组；随机粗化 6 组且每组推进 500 个物理时间步，建议最后运行。所有正式数据增量写入同一个 `MBE/doc/3d_order1/results/data.mat`。中断后重启同一类别的 VS Code 任务，已完成组从 MAT 复用，未完成组从检查点续算。不要同时启动两个批处理写同一个结果目录。

运行中的 `MBE/doc/3d_order1/results/.work/progress.json` 记录最近完成的工况；当前工况的 `runs/<工况编号>/diagnostics.csv` 逐物理步写入。批处理控制台每完成一组会报告状态。任一工况失败时，该批返回错误，保留已有 MAT 和工作目录；查看该工况的 `summary.json` 与 `solver.log`，不要把失败项当作已完成结果。

`MBE 3D: list experiments` 只读取清单，不计算或写结果。`MBE 3D: plot saved results` 独立调用 MATLAB R2026b 绘图；计算始终由 C++ 完成。已完成数据从 MAT 直接复用，参数改变须使用其他结果目录。已有 MAT 中未选中的运行原样保留，不恢复整套 CSV 体数据，也不重复解析旧运行。

## 短验证与正式结果分开

在 VS Code 依次选择 `MBE 3D: smoke C++ solve`、`MBE 3D: plot smoke results`。

短验证只运行 `8^3`、`tau=0.02,T=0.04`、非零均值 0.2 的 SS/NSS 三求解器，共六项，保存在 `MBE/doc/3d_order1/checks/smoke`。它验证实际时间推进、MAT 导出与残差图；精度及粗化正式项仍标为待计算，不能把短验证当作正式实验结果。

## 存储与恢复

每条 C++ 运行的体数据使用 `fields.bin`，不输出庞大的三维 CSV。存储次序为 `(i*Ny+j)*Nz+k`；MAT 中转换为 `Ny×Nx×Nz×Ns`，横轴 x、纵轴 y、第三轴 z。

临时文件放在 `MBE/doc/3d_order1/results/.work`。失败或中断后用相同配置加 `--resume` 读取两槽检查点；未完成的检查点保留，全部完成后清理临时目录。MAT 先写临时文件并验证后再替换旧文件。所有已完成记录保留实际参数、可执行程序指纹、墙钟耗时和求解器统计，不将旧计时重标为新测量。

第 2 个物理步的残差拟合使用全部有限正值点，包含有效的 k=0；拟合仅由 MATLAB 完成。图表不比较 FFT 次数。三维演化图显示保存体数据的中面切片，完整三维场仍保存在 MAT 中。
