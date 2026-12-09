# 三维 MBE：SS 与 NSS

沿用二维的周期 CCFD、凸分裂和标准 ADMM 框架，支持 `ADMM`、`ADMM_J`（ADMM 加可选目标函数线搜索）与 `PSD`。数值求解使用 C++17/OpenMP，实验调度和 MAT 打包使用 Python，绘图及残差拟合使用 MATLAB。

## 离散与模型

区域为 `(0,Lx)×(0,Ly)×(0,Lz)`，单元中心保存标量，三个方向面空间保存梯度与向量场，要求 `h=Lx/Nx=Ly/Ny=Lz/Nz`。所有方向周期，不保存重复边界或幽灵单元。

提升梯度为

```text
B u = (Dx+ u, Dx- u, Dy+ u, Dy- u, Dz+ u, Dz- u) / sqrt(2),
K = B* B = -Δh.
```

仍除以 `sqrt(2)`，使 `K` 对应标准七点负拉普拉斯；辅助变量和乘子各有六个独立分量。离散内积为 `h^3 sum(u*w)`。代码中 `K_h`、`compute_negative_divergence` 明确表示负号，`compute_laplacian` 表示 `Δh`。

设 `q=|Bu|^2`，两模型的离散能量为

```text
SS:  ε²/2 ||Δh u||² + h³/4 sum((q-1)²),
NSS: ε²/2 ||Δh u||² - h³/2 sum(log(1+q)).
```

演化采用 L2 梯度流。SS 的凸势为 `|v|^4/4`，显式斜率系数为 `1`；NSS 的凸势为 `β|v|²/2-log(1+|v|²)/2`，显式系数为 `β`，要求 `β>=1`。FFT 线性子问题、逐点六维径向近端、原始／对偶残差与原方程残差验收均延续二维实现。FFT 变换计划、谱分母、邻点索引、工作数组及线搜索缓存会复用。

## 代码位置

| 文件 | 用途 |
|---|---|
| `include/Grid.h`, `src/Grid.cpp` | 三维网格、七点算子、六分量提升与离散内积 |
| `include/FFTSolver.h` | 三方向 FFT 与谱空间线性求解 |
| `src/NonlinearSolver.cpp` | SS/NSS 势、非线性梯度和径向近端 |
| `src/ADMMSolver.cpp`, `src/PSDSolver.cpp` | 两类求解器及公共验收标准 |
| `include/lineSearch.h`, `src/lineSearch.cpp` | 可选 ADMM 目标函数线搜索 |
| `src/InitialCondition.cpp` | 初值；修改自定义初值可在此添加分支 |
| `src/main.cpp` | 单次运行、制造源、统计、快照、断点恢复 |
| `experiments/manifest.py` | 实验参数和 SS/NSS 清单 |
| `matlab/plot_mbe_experiments.m` | 三维数据的精度、演化切片与效率图表 |

## 参数与初值

实验配置由 `experiments/manifest.py` 定义，VS Code 数值任务会自动完成编译。[config.cfg](config.cfg) 是单次求解的参数示例。改用 NSS 时设 `model=NSS,beta=2,rho=2`；三维的 rho 目前沿用二维候选值，尚未进行三维寻优。求解器通过 `method=ADMM/ADMM_J/PSD` 切换；也可设置 `admm_line_search=true/false`。PSD 自身的方向线搜索不受 ADMM 选项控制。

初值可选 `constant`、`smooth_modes`、`literature_two_mode`、`cauchy_smooth`、`smooth_random`、`uniform_random` 或精度测试的 `mms`。单次 C++ 随机初值使用固定种子的 `mt19937_64`；正式随机粗化通过实验入口生成、保存并复用共同的 PCG64 初场。可用 `initial_file` 读取小端 float64 原始场，存储顺序为 `(i*Ny+j)*Nz+k`，默认保留其实际均值。

相同配置中断后追加 `--resume`。检查点保存高度、六分量辅助变量和乘子、累计统计与初始均值；恢复时截断检查点之后的输出，再继续计算。实验批处理若在首个检查点之前中断，会在确认工作目录归属后，从相同初场重新开始。输入场和参数必须匹配，修改 `T` 也视为不同配置。已有数值数据的目录不能直接从头覆盖，请使用新目录。

## 在 VS Code 手动运行

用 VS Code 打开工作区根目录 `H:\phd\research\phase_filed`。通过 **Terminal → Run Task** 依次选择 `MBE 3D: list experiments`、`MBE 3D: run C++ experiments`。运行任务会提示选择 `accuracy`、`efficiency`、`coarsening` 或 `all`；建议前三类分批执行，长时间粗化放在最后。每批在 VS Code 终端自动编译并运行 C++ 求解器，数据增量写入同一个 `MBE/doc/3d_order1/results/data.mat`。中断后重新运行同一类别即可续算。

全部算完后单独选择 `MBE 3D: plot saved results`，由 MATLAB R2026b 绘图。`MBE 3D: smoke C++ solve` 和 `MBE 3D: plot smoke results` 分别用于短验证和绘图，结果单独保存在 `MBE/doc/3d_order1/checks/smoke`。详细步骤见[实验说明](experiments/README.md)。

正式清单包括时间阶、空间阶、不同 epsilon 的随机粗化以及随网格／步长变化的求解器效率。三维粗化默认 `64^3,(0,6.4)^3,tau=0.1,T=50,epsilon=0.1/0.15/0.2`。详细参数见 [experiments/README.md](experiments/README.md)；`MBE 3D: list experiments` 只查看清单。

正式结果只保留 `MBE/doc/3d_order1/results/data.mat`，以及 `SS`、`NSS` 各自的 `accuracy.pdf`、`coarsening.pdf`、`efficiency.pdf` 和 `results.txt`。临时快照采用 `fields.bin`，完成打包后清理临时工作目录，未完成的检查点保留。MAT 中高度等场采用 `Ny×Nx×Nz×Ns`，保存完整体数据；演化图显示明确标注的 `z=Lz/2` 切片。

MATLAB 重绘：

```matlab
addpath('MBE/code/3d_order1/matlab');
plot_mbe_experiments('MBE/doc/3d_order1/results');
```

报告含参数、总墙钟耗时、求解内核耗时、平均／最大迭代次数、精度表，以及第 2 个物理步残差的全点线性拟合。沿用历史字段名 `cpu_seconds`，其含义是实际经过的墙钟秒数。

## 已做的代码验证

```powershell
& 'G:\CMake\bin\ctest.exe' --test-dir MBE/build/3d_order1 --output-on-failure
```

测试覆盖非二次幂及非立方网格的算子与 FFT、纯 z 方向模式、六分量近端、两模型三方法、非零均值／源项、ADMM 状态恢复和并行一致性。另外已做短制造解检查，观察到时间一阶、空间二阶，并验证磁盘断点恢复逐值一致。六项短验证及 MATLAB 绘图已通过。正式 58 项三维实验尚未运行。
