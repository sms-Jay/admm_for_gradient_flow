# 二维 MBE：SS 与 NSS 数值实验

实验展示按模型划分，每个模型只保留三类：光滑初值的时间／空间收敛、随机初值粗化、三种求解器的效率比较。当前选择表是 [experiments/selected_suite.json](experiments/selected_suite.json)；该表描述需要展示的工况，缺少运行记录的项目明确列为待补。

## 输出目录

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

`data.mat` 保留全部历史原始记录。旧 E1–E7 独立图、罚因子扫描图、旧总报告以及过期的运行日志和检查点已清理；需要展示的结果统一保留在上述目录中。

## 当前统一设置

| 项目 | SS | NSS |
|---|---|---|
| 模型 | 四次势、有斜率选择 | 负对数势、无斜率选择 |
| 固定 ADMM 罚因子 | `rho=1` | `rho=2` |
| 凸分裂 | 原 SS 格式，显式斜率系数为 1 | `beta=2` |
| 粗化轨迹求解器 | ADMM-S | ADMM-S |
| 效率比较 | ADMM、ADMM-S、PSD | ADMM、ADMM-S、PSD |

这里的罚因子是已有测试中选定的固定值，不是逐物理步挑选的值。PSD 不使用 ADMM 的 `rho`；SS 的原四次势分裂也不使用 NSS 的 `beta` 参数。新计算使用 16 线程，历史记录保留其实际线程数与耗时。

### 1. 光滑初值收敛

制造解采用 `u*(x,y,t)=cos(t)sin(x)sin(y)`。时间研究固定 `128^2` 网格，用半离散制造源隔离时间误差，取 `tau=1/20,1/40,1/80,1/160,1/320,1/640`，终点 `T=1`。

精度测试统一使用普通 ADMM。空间研究采用 `source=mms_space`：让制造解在连续空间精确满足既有凸分裂时间格式，用时间离散制造源消除时间截断误差，再固定 `tau=0.01,T=1`，比较 `N=16,32,64,128` 的空间误差。两个模型分别计算，旧 SS 的 `tau∝h²` 联合加密记录仅留档。

`accuracy.pdf` 合并时间与网格收敛曲线；`results.txt` 保存 L2、Linf 误差及观测阶。缺少结果时保留清楚的待补标记。

### 2. 随机初值粗化

两个模型统一使用 `(0,12.8)^2`、`256^2`、`mobility=1`、`T=50`，只取一档固定步长 `tau=0.1`，使用 ADMM-S；比较 `epsilon=0.03,0.05,0.1`，这里列的是 epsilon 本身。初场共用保存的 PCG64 随机场，种子 `20261027`，幅度 `[-0.001,0.001]`，保留实际均值。

`coarsening.pdf` 合并不同 epsilon 在 `t=0,1,10,50` 的高度演化，并集中展示能量、粗糙度和 RMS 坡度。NSS 能量保留负值，使用线性纵轴。两个模型已有的 epsilon=0.03 轨迹直接复用，epsilon=0.05/0.1 各补两条模型轨迹。

### 3. 求解器效率

统一采用双频光滑初值 `0.1*(sin(3x)*sin(2y)+sin(5x)*sin(5y))`、`(0,2pi)^2`、`epsilon=0.03`、`mobility=1`、`T=1`。在固定 rho／凸分裂设置下，比较 `N=64,128,256` 与 `tau=0.01,0.1` 的三种求解器。

`efficiency.pdf` 集中展示随网格、步长变化的总耗时和平均迭代次数，以及代表工况第 2 个物理步的原方程残差。拟合使用全部有限正值点，包含有效的 `k=0`，保留 R² 与拟合状态；不展示 FFT 次数。

`results.txt` 记录总墙钟耗时、求解内核耗时、平均／最大迭代次数及拟合结果。各方法共用物理参数、初场、离散格式和原方程容差；ADMM 另有分裂残差验收。计时为不同批次的单次实测，不称为重复测量均值。

SS 的 18 组效率记录直接复用；NSS 的 PSD 六组及 rho=2 的 256² ADMM／Search 四组复用，补充 64²／128² 的八组 ADMM／Search 记录。不会将其他 rho 的记录拼入固定 rho 曲线。

## 在 VS Code 手动运行

用 VS Code 打开工作区根目录 `H:\phd\research\phase_filed`，通过 **Terminal → Run Task** 选择 `MBE 2D: list experiments` 或 `MBE 2D: run C++ experiments`。后者会提示选择 `accuracy`、`efficiency`、`coarsening` 或 `all`，在 VS Code 终端编译并运行 C++ 求解器，已完成的配置直接复用。

数值数据写入 `MBE/doc/2d_order1/results/data.mat`。完成计算后，单独选择 `MBE 2D: plot saved results`，由 MATLAB R2026b 绘制 PDF 和汇总 TXT。当前选择表共 62 项，均已有完成结果；历史数据仍保存在 MAT 中。检查点机制继续保留，尚未完成的配置不会标为成功。

## 数值代码位置

- `include/Config.h`：模型与参数。
- `include/Grid.h`、`src/Grid.cpp`：周期 CCFD 网格、离散算子、内积。
- `src/NonlinearSolver.cpp`：SS/NSS 势能、非线性梯度与近端求解。
- `src/ADMMSolver.cpp`：共同 ADMM 框架和模型分支。
- `include/FFTSolver.h`：FFT 线性求解和缓存。
- `src/lineSearch.cpp`：可选目标函数线搜索。
- `src/PSDSolver.cpp`：预条件最速下降。
- `src/experiment_main.cpp`：实验入口与制造源。
