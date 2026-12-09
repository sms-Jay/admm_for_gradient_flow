# MATLAB 绘图

默认展示按 SS、NSS 分类，每个模型只保留精度、随机粗化和求解器效率三份 PDF，以及一份 TXT。所有原始运行仍共用一个 `MBE/doc/2d_order1/results/data.mat`，绘图不修改或重新打包 MAT。

在 VS Code 中选择 `MBE 2D: plot saved results` 即可调用 MATLAB R2026b 重绘。也可在已打开的 MATLAB 中只执行绘图：

```matlab
addpath('H:/phd/research/phase_filed/MBE/code/2d_order1/matlab');
plot_mbe_experiments('H:/phd/research/phase_filed/MBE/doc/2d_order1/results');
```

本机使用 MATLAB R2026b。绘图入口只保留当前 SS/NSS 实验展示，不再提供旧 E1–E7 全量模式或单独的罚因子扫描模式。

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

`experiments/selected_suite.json` 是展示选择表，统一指定模型参数、精度序列、粗化配置和效率配置。绘图按表读取已有运行；未完成的配置在 TXT 和图中标为 `pending`，不生成替代数据或虚构拟合。

| 输出 | 内容 |
|---|---|
| `accuracy.pdf` | 光滑制造解的时间、空间误差；离散 L2／Linf 误差与阶数写入 TXT |
| `coarsening.pdf` | 固定 `tau=0.1`、`T=50`，比较 `epsilon=0.03,0.05,0.1`；第一页为 `t=0,1,10,50` 的高度，第二页为能量、粗糙度和 RMS 坡度 |
| `efficiency.pdf` | 固定已选参数，比较三个求解器；三页依次展示网格变化、步长变化、代表工况第 2 个物理步的原方程残差 |
| `results.txt` | 参数、精度表、实际墙钟／内核耗时、平均／最大非线性次数及全点残差拟合 |

精度测试使用普通 ADMM。时间测试使用半离散制造源，空间测试使用固定时间步的时间离散制造源 `mms_space`，去除精确状态上的时间离散缺陷。原来随 `tau` 正比于 `h^2` 加密的 SS 序列仍保存在原始数据中；若选择它们，图和报告明确标为联合时空误差，不称为纯空间阶。

粗化使用 ADMM-S，网格为 `256^2`、区域为 `(0,12.8)^2`，共用保存的 PCG64 随机场和实际初始均值。所有已选 ε 和模型的初始数组必须逐值相同。每个模型的高度页使用统一色限，周期边界通过包裹一圈单元闭合显示。能量保持原符号，NSS 的负对数能量使用线性纵轴。统计曲线使用已接受的原始样本，不进行平滑。

效率比较只用光滑双频初值，`N=64,128,256`、`tau=0.01,0.1`、`T=1`，每个模型固定已选参数：SS 取 `rho=1`，NSS 取 `rho=2,beta=2`。方法为 ADMM、ADMM-S、PSD。PSD 不使用 ADMM 罚因子，TXT 对应列写为 `N/A`；同一工况的物理参数、初场、线程数及原方程残差容差必须一致。ADMM 继续满足原始／对偶残差检查。

残差拟合调用 `fit_admm_linear_rate(..., 0, 'all')`，使用第 2 个物理步的全部有限正值点，包括有效的 `k=0`。报告给出 `q`、`R^2`、点数、首次方程阈值通过位置及实际停止位置；拟合较差时保留实际状态。单步拟合因子与全程总效率分别解释。耗时保留各配置实际单次测量和原批次信息，不解释成重复测量平均值。

`plot_mbe_run.m` 保留为 C++ 独立调试输出的绘图工具；正常实验统一使用上面的 `plot_mbe_experiments` 入口。
