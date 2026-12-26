# MBE–PFC 文献基准实验

## 当前 SecADMM 论文

请从仓库根目录运行。首次使用请按[根目录说明](../README.md#build-and-self-check)
编译并完成小网格检查。[SecADMM 实验指南](secadmm/README.md)列出了网格与时间步长加密、
求解器效率、三维 PFC 双晶核生长和二维 SS 粗化的运行入口。

Git 仓库只提供源码和配置。使用新生成的数据时，请按各实验说明汇总和绘图。
如已有独立数据包 `SecADMM_code.zip`，可按[归档数据复核](secadmm/README.md#rebuild-from-the-supplied-data)
和 [MATLAB 绘图说明](secadmm/README.md#matlab-vector-graphics)重建论文图表。

## 其他实验

下文介绍早期算例，参数和停机准则以各组配置为准。
计算使用现有 CCFD 与一阶/稳定化 BDF2 凸分裂，绘图使用 MATLAB R2026b。
文献问题的区域、物理参数、边界和初值写入配置，参考格式与空间离散差异写入图注。

## VS Code 入口

本地开发环境的 `.vscode` 任务未随 Git 分发。从 GitHub 下载后可使用下方的 PowerShell 命令。
已配置任务的工作区可在“终端 → 运行任务”选择：

- `Experiment: list cases` 查看文献配置和依赖。
- `Experiment: build C++` 构建 `experiment/build/literature/phase_experiment.exe`。
- `Experiment: check C++` 构建后执行方形/矩形网格、梯度、独立 PDE 残差和三求解器检查。
- `Experiment: verify implementation` 检查文献参数、制造源、参考解接口、分段推进和断点恢复，并生成实际短计算的绘图检查数据。
- `Experiment: smoke C++` 运行9个12×12网格、2步的短检查。
- `Experiment: run C++` 选择实验组和 RunId。`all` 表示所选组的全部配置。再次运行时会复用已完成的算例，并从匹配的检查点继续未完成的算例。
- `Experiment: resume C++` 与运行任务使用相同的续算逻辑。选择相同的实验组、RunId 和结果子目录即可。上次停止点晚于检查点时，会重算这段时间层。
- `Experiment: plot results` 选择运行时的结果子目录，只读取已保存数据。
- `Experiment: plot smoke` 绘制短检查结果。

VS Code 任务和命令行默认使用 `experiment/results`。运行、续算和绘图都填写同一结果根目录 `results`，程序会根据当前实验编号选择相应子目录。E1、E2、E3、E5、E6 和 E8 的原始运行保存在各组的 `runs/`，E4 和 E7 的数据分别保存在 `E4/3d_nss/` 和 `E7/3d_dual_bcc/`。
各组的 PDF 和表格与数据放在相应实验目录，跨实验的清单和汇总报告位于 `_shared/plan.csv` 和 `_shared/results.txt`。短检查使用独立的 `experiment/build/smoke_literature`。
原有的旧版 `results` 已归档到 `experiment/archive/legacy_results_20261118`，可通过 MATLAB 的旧报告入口读取。
超算脚本集中在 `experiment/slurm/`。从仓库根目录提交时，E3 用 `sbatch experiment/slurm/run.slurm`，E4 用 `sbatch experiment/slurm/run_2.slurm`。

| 实验组选项 | 内容 |
|---|---|
| E1 | SS、NSS、PFC 的时间精度实验，共 54 组，含可复用的 MBE 核验 |
| E2 | 三种求解器的 100 步效率对比，以及 NSS 的罚参数扫描 |
| E3 | SS 与 NSS 的二阶二维随机粗化，统一取 tau=0.01、T=1000 |
| E3extend | NSS 从 T=1000 延伸到 6000、300000，包含分段边界 BE 重启 |
| E4 | 128³ 三维 NSS 随机粗化 |
| E5 | 单晶核 tau=1、0.5 对照，精确矩形区域 |
| E6 | SS 全程 100 步的四档 epsilon_m 敏感性，共 12 组 |
| E7 | 三维异取向双 BCC 晶核生长 |
| E8 | 二维 SS、PFC 的固定残差容差迭代次数随网格与时间步的变化 |
| E9 | 同一首个 BDF2 步中，按网格数组上的绝对投影残差比较 ADMM、ADMM-Search、PSD |
| E10 | 同一 ADMM 实现上的固定松弛与自适应搜索对照，含完整轨迹和共享历史的单步对照 |
| all | 依次安排精度、求解器成本与罚参数扫描、单晶和粗化，包含长计算 |

正式执行顺序按方案先验证 E1 的误差表、图和检查报告，再进行性能与物理实验。
`all` 完成 E1 后会停在性能实验之前；先运行绘图任务，只有当前源码和配置的
`E1/E1_validation.json` 为 `passed` 时，再次选择 `all` 才会复用已完成数据并继续。
`all` 包含 E3 的首轮长期问题。NSS 的 6000/300000 延伸由 `E3extend` 运行。
单独运行 `E3` 时，`E3_SS_T1000` 和 `E3_NSS_T1000` 各从随机初场起算，可使用空的结果目录。

```powershell
.\experiment\run_experiment.ps1 -Experiment E1 -List
.\experiment\run_experiment.ps1 -Experiment E1
.\experiment\run_experiment.ps1 -Experiment E2
.\experiment\run_experiment.ps1 -Experiment E3 -List
.\experiment\run_experiment.ps1 -Experiment E3
```

`-Results` 可以指定独立结果根目录。C++ 也支持 `--config case.cfg` 与 `--key value`。
`--stop_after N` 在接受第N步并保存检查点后退出，之后移除该选项并使用 `--resume true`。
失败时保存最后已接受的时间层、停止原因和诊断，完成后删除检查点。

## E8 网格一致的内迭代次数

E8 比较首个 BDF2 步达到归一化残差阈值所需的内迭代次数。双周期区域为 $(0,2\pi)^2$，采用 $N\times N$ 单元中心差分，$N=32,64,128,256,512$，$h=2\pi/N$。两组均无源，$M=1$，$\sigma=1/8$，$\rho=1$。所有运行使用 4 个线程。

| 模型 | 方程参数 | 单元中心采样初值 | 时间步长 |
|---|---|---|---|
| SS | $\varepsilon_m=0.03$ | $0.1[\sin(3x)\sin(2y)+\sin(5x)\sin(5y)]$ | $0.0025,0.01,0.04$ |
| PFC | $\epsilon=0.35$ | $-0.35+0.1\cos(x)\cos(y)$ | $0.03125,0.125,0.5$ |

每个 $(N,\tau)$ 先用标准 ADMM 完成一步 BE，容差 $10^{-10}$，保存 $u_h^0,u_h^1$。随后 ADMM 和 ADMM-Search 共享这两个历史层，各自求解 $t=2\tau$ 的 BDF2 步。两者都以 $u_h^1$ 为初猜，初始乘子置零。ADMM-Search 首次内迭代使用单位步，后续松弛区间为 $[0.1,1.9]$。每档运行一次，迭代上限为 160。比较指标是首次经完整残差核验达到 $R_h^{(k)}\leq 10^{-8}$ 的迭代编号。时间步验收另有能量和质量检查。

在各模型最小的 $\tau$ 下，对 $N=64,512$ 的相同 BDF2 步另做 $10^{-15}$ 容差探测，最多 110 次迭代。记录维持 Fourier 系数得到的原目标残差、尾部范围与停止原因。稠密网格上由物理数组重新 FFT 的诊断量另列为 `reconstruction_R_h`。它使用同一算子和归一化分母，反映重新变换后高频舍入误差的放大。严格探测触及上限时保留完整迭代历史。

从仓库根目录运行：

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\experiment\run_experiment.ps1 -Experiment E8 -List
powershell -NoProfile -ExecutionPolicy Bypass -File .\experiment\run_experiment.ps1 -Experiment E8
python .\experiment\scripts\summarize_e8.py
```

原始数据、主实验汇总表 `E8_summary.csv`、严格容差探测 `E8_roundoff.csv` 和论文表格 `E8_iterations.tex` 写入 `experiment/results/E8/`。指定自定义结果根目录时，运行入口使用 `-Results`，统计入口使用 `--results`。

用已有的归档历史绘制论文四面板图时，在 MATLAB 的仓库根目录运行以下命令。

```matlab
addpath('experiment/matlab')
plot_e8_mesh_residuals('experiment/results')
```

## E9 绝对残差与 E10 松弛消融

这两组使用 [solver_studies.json](configs/solver_studies.json) 选择原清单中的 E8 和 Table 2 配置。通过 `-Experiment E9` 或 `-Experiment E10` 单独运行。原有 `all` 任务的范围保持不变。以下命令从工作区根目录运行，使用同一 MinGW Release 构建。

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E9 -List
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E9 -Smoke
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E10 -Smoke
$env:Path = 'H:\MinGW\mingw64\bin;' + $env:Path
& 'G:/CMake/bin/ctest.exe' --test-dir experiment/build/solver_studies --output-on-failure
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E9
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E10
```

默认结果根目录为 `experiment/results`，短检查使用独立的 `experiment/build/smoke_literature`。完整运行可通过 `-Results <path>` 写入另一个结果根目录。相同命令重用已有的同配置完整运行或失败记录。中断的原始数据会保留，重新计时可使用新的结果目录。`-StudyPhase summarize` 从现有记录重建汇总，`-StudyPhase paired` 在 E10 的参考轨迹就绪后只运行配对单步。

**E9。** SS 取 `tau=0.01`，PFC 取 `tau=0.125`，其余设置和冷启动沿用 E8。优先读取 E8 中对应的 `replay.bin`，它的第二条记录提供共同的 BE 更新场和上一层场。缺文件时，按同一 BE 配置生成一次并保存在 `E9/histories/`。先导在两模型的 `N=512` 上分别运行三种求解器，统一阈值为 `1e-6`，达标后按同一阈值运行 30 个正式对照。BE 历史的成本不计入 E9。

每次扫步用当前原变量网格数组重新变换，应用 CCFD 的二次算子和历史载荷，并独立计算非线性项及投影。PFC 去除常数模态。残差范数使用单元体积权重，不使用初始残差归一化。独立复算记录在 `absolute_history.csv`，包含维护表示与网格表示的两个原残差范数，以及从第零轮起累计的复算 FFT 与耗时。常规求解器 FFT 与计时另记。`absolute_summary.csv` 保存首次达标轮次、最终值、验收状态和停止原因。`E9_pilot.csv` 与 `E9_summary.csv` 分别汇总先导和正式矩阵。如触及迭代上限，首次达标索引为 `-1`，并保留最后的未验收场用于复核。

**E10。** 复用 Table 2 的 SS 和 PFC BDF2 各 100 步轨迹、BE 启动、`rho=1`、16 线程、归一化残差阈值 `1e-8` 和验收规则。每个内层的首轮使用单位步，后续分别固定为 `1.0`、`1.5`、`1.8`，或在 `[0.1,1.9]` 内执行现有目标函数搜索。固定步长更新与 Search 共享同一组子问题和同步原变量、乘子更新式。各策略交错、串行运行三次，每次都有独立输出目录。计时取 `time_history.csv` 的 `solve_seconds`，含组装、内迭代、搜索和验收，排除输出写入。正反变换各计一次。每轮的 `residual_l2` 为内部完整投影梯度的原范数，可与同轮的 `R_h` 对照。

逐步迭代数见 `time_history.csv`，逐扫记录见 `iteration_history.csv`。目标评价计入实际计算的试探目标差，导数求根的评价单独计数。步长来源分别记录首扫、固定步、搜索接受、搜索回退和普通步修复。用第一遍固定 `alpha=1` 轨迹的 `replay.bin` 冻结第 2、50、100 步的历史与载荷。各策略使用相同原变量初猜和零乘子。配对记录与整段各自推进的记录分别汇总。`E10_raw.csv` 保存原始重复，`E10_cost.csv` 报告中位数和范围，`E10_paired.csv` 保留单步配对，`E10_search_comparison.csv` 给出 Search 相对两个固定松弛的成本差，正值表示节省。

`solve_seconds` 是求解墙钟时间。`solve_cpu_seconds` 是相同计时范围内的进程 CPU 时间，在本次 Windows 运行中由 `GetProcessTimes` 读取进程各线程的用户态和内核态 CPU 时间。E10 的原始重复记录、配对结果、成本统计和节省量分别列出这两个指标。

数值数据位于 `E9/runs/<case>/repeat_1`、`E10/runs/<case>/repeat_<n>` 与 `E10/paired/<case>/repeat_1`。每次运行的命令、构建指纹和回放文件的 SHA-256 一并保存。回放由 `PFRPLY2` 头和逐步记录构成，每条记录含步号、时刻、上一层场、再上一层场和源项，数组为按单元排列的双精度数。

此批正式结果使用 AMD Ryzen 9 6900HS、MinGW GCC 16.1.0 Release 构建、OpenMP 16 线程和程序自带的周期 FFT。可用已安装 NumPy 的 Python 复核 E9 终点残差、E10 逐扫步长和成本汇总，命令为 `python experiment/tests/verify_solver_studies.py all`，只读归档，不重新求解。

绘图只读取保存的 CSV。E10 并排呈现 SS 和 PFC 在四种策略下逐时间步的迭代数中位数，两图共用纵轴范围和图例。MATLAB R2026b 复用项目的数学字体和矢量导出接口，文件写入 E9 和 E10 的结果目录。

```powershell
& 'G:/MATLAB/R2026b/bin/matlab.exe' -wait -batch "addpath('experiment/matlab'); plot_e9_absolute_residuals('experiment/results'); plot_e10_relaxation_ablation('experiment/results');"
```

也可在 VS Code 中运行 `Experiment: plot E9` 和 `Experiment: plot E10`。

## 与文献的对应

| 组别 | 已实现设置与需注明的改动 |
|---|---|
| E1（MBE） | `cos(t)sin(x)sin(y)`，T=1，nu=0.1，代码 epsilon=sqrt(0.1)，连续解析源，40/80/160/320步，512²主网格，1024²影响核验。固定步长 CCFD/凸分裂与实际 BE 启动 |
| E1（PFC） | Li–Qiao §4.1 的完整无源初值，(0,32)²，512²，T=2，epsilon=0.05/0.5，32/64/128/256步。正式参考为同空间算子的 8192 步 BDF2/BE 解，已有 16384 步解用于减半核验 |
| E2 | SS tau=.01、NSS tau=.004、PFC tau=1 的首 100 步，每个模型分别使用一阶和二阶格式。同一工况下三个求解器共享初态和时间格式，各跑三次。SS、NSS 沿用 E3 的随机初场，PFC 沿用 E5 的单晶核 |
| E3 SS | (0,12.8)²，512²，epsilon=.03，tau=.01，T=1000，共 100000 步 |
| E3 NSS | (0,12.8)²，512²，epsilon=.02，tau=.01，T=1000，共 100000 步。采用改编初场与统一步长，后续 `E3extend` 分别取 tau=.04 到 6000、tau=.16 到 300000，变步长边界执行 BE 启动 |
| E5 | q=sqrt(3)/2，Lx=20pi/q，Ly=12sqrt(3)pi/q，256×266，epsilon=.325，T=150，tau=1/.5。全局晶格因子和中心窗函数，实际初始质量作为基线 |

PFC参考的 BDF2 与文献 IFRK4 属于不同参考格式，报告中明确记录。
PFC 的 8192 步参考轨迹使用 `R_h <= 1e-11`，16384 步参考轨迹使用 `R_h <= 5e-11`，以避开后者观察到的双精度残差平台。
默认的 E1 批量运行复用已完成的 8192 步参考解。已有 16384 步结果可直接用于核验，也可以按 `-RunId` 单独重算。
MATLAB 将参考轨迹再减半的变化与最细被测误差比较，阈值取1%；未满足时报告需要进一步加密。
E1 的内层容差解差与三求解器解差按主离散误差的5%核验，空间影响按最细时间误差的10%核验。
E1观察阶数及检查项写入 `E1_accuracy.csv`、`E1_validation.json`，缺失数据状态为 pending。
这些数值检查与实际误差表共同用于判断是否进入渐近区间。
选 `E1` 时会自动安排 SS 和 NSS 的一阶与二阶 1280 步参考解，已完成的轨迹直接复用。
E1 的精度图有两份。`E1_MBE_time_accuracy.pdf` 将 SS 和 NSS 的一阶、二阶 40/80/160/320 步解分别与同阶的 1280 步解对比。
参考轨迹用 PSD 求解，细实线表示有限参考步长下的 `|tau^p - tau_ref^p|`。配套 `E1_MBE_time_accuracy.csv` 保存两种范数的实测误差和观测阶。
`E1_PFC_accuracy.pdf` 使用 8192 步参考解，对应的误差与观测阶保存在 `E1_accuracy.csv`。该表也保留 MBE 的解析解误差供精度核验。
E1 按总步数的 0%、20%、40%、60%、80%、100% 保存最近的六帧场数据。
演化图取 512² 主精度组中最细的时间网格，MBE 为 320 步，PFC 为 256 步，按模型、阶数和 PFC 的 epsilon 各出一份。
`E1_fields/<算例 ID>.pdf` 每份一页，按 2×3 排列并共用色标。
同一批最细主算例的 ADMM 收敛图写入 `E1_ADMM_convergence/<算例 ID>.pdf`。
图上保留中间时间步的初始残差（`k=0`）。观测收缩因子 `q` 和拟合线使用从 `k=1` 起的全部有限正残差。E2 的罚参数扫描采用相同口径。
按原入口重新运行 `E1` 后，新数据写入各算例的 `repeat_1_fields`，旧数据保存在 `repeat_1`。
MBE 的 16 组空间、容差和求解器核验会复用参数、可执行文件指纹和残差均匹配的已完成数据，绘图时仍用这些数据核验。
PFC 的 8 个求解器一致性核验保留在清单中，可通过 `-RunId` 单独运行。报告记录完成数。
随后对同一目录运行 `Experiment: plot results`。

**论文方法段**。在选定的时间层，记离散目标梯度为 `r^k`，用 `R_h^k = ||r^k||_{2,h}/max(1,||r^0||_{2,h})` 表示残差。为减少初始迭代的瞬态对收缩率估计的影响，从第二个残差点（`k=1`）开始，用所有有限且为正的 `R_h^k` 对 `log(R_h^k) = a + k log(q)` 做最小二乘拟合。同一时间层的归一化因子只改变截距 `a`。残差图采用对数纵轴并保留 `k=0`，E2 的表格对每次重复分别拟合后取 `q` 的中位数。

## 共同目标、罚参数和有限精度

三种方法使用同一未缩放离散目标、空间算子、时间格式和初始物理状态。
PFC在固定质量子空间评估梯度。共同停止量为
`R_h = norm(gradient J) / max(1,norm(initial gradient J))`。原始 CSV 中对应的列名是 `R_h`，有约束时先投影梯度。早期 CSV 的残差列名在读取时转换。

线性状态以完整复数 FFT 系数保存，计算原目标的梯度时使用
`q .* uhat - rhs + FFT(nonlinear_gradient(u))`，再反变换到物理网格取加权范数。
这保留同一个 CCFD 离散算子，同时避免把已舍入的物理场再次 FFT 后乘以四阶高频系数。
ADMM、ADMM-S、PSD均使用这一完整目标梯度，所有必要变换计入FFT和耗时。
ADMM-S 表示带线搜索的 ADMM，S 对应 Search。已存配置和检查点使用兼容键 `ADMM_J`，命令行的 RunId 同时接受 `ADMM_S` 和原有写法。
另外重算物理场的梯度并记录 `reconstruction_R_h`，用于识别场重构中的舍入放大。
检查点保存实际FFT状态，恢复后继续使用同一状态表示。

E2 使用用户提供的 NSS 理论推荐值 `rho_hat=sqrt((beta-1)(beta+1/8))`。
当前 beta=2 时 rho_hat 约为 1.45773797371133，ADMM 和 ADMM-S 分别扫描 rho/rho_hat=2^j，j=-2、-1、0、1、2。
每个求解器与罚参数的组合从同一个 NSS 随机初场出发，以固定 rho 连续推进 100 步（tau=.004，T=.4），重复三次。
记录第 50 步（t=.2）的内迭代残差，用于估计观测收缩因子。
配置分别保存 rho_reference、rho_ratio 和 rho_policy，观测扫描最优值另行报告。
该公式的正值要求 beta>1。
`-RhoPolicyFile` 可用列 `case_id,rho,policy` 提供其他已核对政策。

独立的 ADMM 原始分裂误差和 `F'(v)-lambda` 记录在原始CSV中。
`full_state=true` 才额外要求两者通过；PSD使用共同目标停止条件。
代数测试保存Linf真误差、原始目标差和加权分裂状态误差。
加权状态量标作诊断量，其与某个定理控制量的等同性需要依据相应定理核对。
几何率拟合使用固定相对误差带、最长连续单调段、至少12点、跨2个数量级，区间不足时记录NaN。

求解耗时包含目标准备、实际迭代、搜索、共同残差与验收。
正逆标量二维FFT分别计数，必要的搜索和判停变换全部计入。
进程CPU时间通过操作系统计数器记录，与壁钟时间分开。
重度误差/目标差诊断和磁盘输出单列或排除，完整调用耗时也写入报告。
`E2_cost.pdf` 以表格并列总迭代数、总 FFT 数和求解壁钟时间，三项都取重复运行的中位数。配套 `E2_cost.csv` 保存完整数值。
CSV 也保留进程 CPU 时间和已完成重复次数。一阶和二阶各有三组模型对照，合计 18 个计时配置与 12 个内部容差核验配置。
使用同一结果目录再次运行 E2 时，已完成的基准计时和容差核验直接复用。罚参数对照有 30 条完整轨迹，算例 ID 以 `_Nt100` 结尾。
`E2_rho.csv` 和 `E2_rho.pdf` 比较三次重复的全程迭代总数、FFT 总数、求解壁钟总时间，以及第 50 步的观测残差收缩因子 q 的中位数。每次重复使用第 50 步从 `k=1` 起的全部有限正残差，拟合 `log(R_h)` 对迭代次数的直线，取斜率的指数得到 q。CSV 记录拟合起点和有效拟合次数。报告按标量 FFT 数在已完成候选中记录最低值。
`E2_rho_residuals_discrete.pdf` 并列 ADMM 和 ADMM-S 的第 50 步半对数残差点图。同一个 rho 在两栏使用同色。
SS 的原始离散能量和粗糙度 `W_h` 分别绘于 `E2_SS_energy.pdf` 和 `E2_SS_roughness.pdf`，叠加一阶 BE、二阶 BDF2 及以 BDF2 终点为基准的 `t^(-1/3)`、`t^(1/3)` 参考线。`E2_SS_modified_energy.pdf` 单独显示 BDF2 的修正能量。三张图读取 E2 的 ADMM-S 轨迹，时间范围为 0.01 到 1。
二维粗化演化图由 E3 生成。
原单步代数验证和冻结层重放保留已有算例 ID，可用 `-RunId` 单独诊断。

## E6 的构建、运行与绘图

从工作区根目录执行以下 PowerShell 命令。

~~~powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -BuildOnly
$env:Path = 'H:\MinGW\mingw64\bin;' + $env:Path
& 'G:/CMake/bin/ctest.exe' --test-dir experiment/build/literature --output-on-failure
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E6 -List
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File experiment/run_experiment.ps1 -Experiment E6
$experimentPath = (Resolve-Path experiment).Path.Replace('\','/')
& 'G:/MATLAB/R2026b/bin/matlab.exe' -batch "addpath('$experimentPath/matlab'); plot_experiments('$experimentPath/results');"
~~~

VS Code 的运行任务也可选择 E6 和 RunId `all`。指定单组时可用 `-RunId E6_SS_eps0p03_ADMM_Nt100`、`-RunId E6_SS_eps0p03_ADMM_S_Nt100` 或 `-RunId E6_SS_eps0p03_PSD_Nt100`。
运行和绘图都使用默认的 `results`。完整轨迹的算例 ID 均以 `_Nt100` 结尾。

E6 沿用 E2 的二维无源 SS 算例和随机初场（种子 2026），区域为 `(0,12.8)^2`，网格为 `512×512`。首步 BE，之后稳定化 BDF2，时间步长 0.01，从 0 推进到 1。扫描 `epsilon_m=0.01,0.03,0.05,0.1`，双拉普拉斯系数为 `epsilon_m^2`。每档各运行一次 ADMM、ADMM-S（内部名称 `ADMM_J`）和 PSD。两种 ADMM 全程固定 `rho=1`，各方法每步的共同归一化残差阈值都是 `1e-8`。

原始数据写入 `experiment/results/E6/runs/E6_SS_eps*_Nt100/repeat_1/`。从 `time_history.csv` 按 100 步汇总总内迭代数、总正反 FFT 和求解壁钟时间。时间和 FFT 均包含每步装配、内迭代、线搜索和残差验算，文件 I/O 和绘图单独计算。每次正变换或反变换计一次标量 FFT。`iteration_history.csv` 的 `R_h` 列保存第 50 步的归一化共同最优性残差。计算观测收缩因子 `q` 时，使用该步从 `k=1` 起的全部有限正残差，对 `log(R_h)` 和 `k` 作最小二乘线性拟合，取斜率的指数。

`experiment/results/E6/` 下的 `E6_summary.pdf` 和 `E6_summary.csv` 保存汇总。CSV 另外保留正反 FFT 计数、最大与最后记录的残差、失败步和停止原因。失败或未完成的算例全程成本留空。

## 网格、初场、分段和数据

实验入口支持真实矩形单元 `hx=Lx/Nx`、`hy=Ly/Ny`，
K、B、Bstar、FFT符号和积分权重均使用对应方向的间距或面积。
MBE原入口的四参数Grid构造仍保留其等间距检查，实验入口显式启用矩形单元。

随机初场严格按 `0.05(2r-1)` 生成，采用项目固定种子2026，保留实际采样均值。
SS原文未给种子，NSS原始数组未提供，因此NSS初值实现按方案标为改编。
初始完整数组写入 `initial.bin`，每条主物理轨迹保存实际初始化数组。

轨迹的 `replay.bin` 保存所选时间层的两层历史及源项，并在终点保存下一时间层可用的历史。
SS从t=10继续时使用相同步长的BDF2历史。
NSS分段改变步长时，以边界已接受状态重新做BE首步，输出startup和start_time。
冻结重放核对网格、区域、模型、步长、稳定化和阶数，三种求解器共享相同的冻结问题。

每个算例保存：

- `results.txt`，参数、文献来源、改动说明、实际均值/质量、编译指纹、停止原因和汇总。
- `time_history.csv`，物理/修正能量、质量、粗糙度、斜率、迭代、FFT、壁钟与CPU、两种残差诊断。
- `iteration_history.csv`，选定问题或时间层的真误差、原始目标差、分裂状态诊断与累计成本。
- `initial.bin`、`final.bin`，完整初始化和终点数组，double，按 i*Ny+j 存储。
- `grid_x.csv`、`grid_y.csv`，实际单元中心坐标。
- `source_first.bin`，有源问题第一时间层的实际源数组。其余层按已记录解析公式重建。
- `known_minimum.bin`，单步代数诊断的离散精确最小点。
- `fields.bin`，物理实验的初态与指定时刻快照。
- `replay.bin`、`checkpoint.bin`，冻结问题重放和运行期间的续算状态。

SS能量包含区域面积/4的常数，NSS能量可能为负。
E3 的 SS 和 NSS 候选拟合窗口都是 [10,400]，实际是否避开瞬态与饱和需结合轨迹判断。
窗口和拟合斜率同时输出，缺少足够数据时不拟合。
E3 每种模型用二阶 BDF2 和 ADMM-S 跑一条轨迹。两组都保存 t=0、10、50、100、400、1000 的六帧。
`E3_SS_fields.pdf` 和 `E3_NSS_fields.pdf` 各用两页分别画高度与拉普拉斯，每页 2×3 排列并共用色标。
E5 两种步长的快照使用相同色标，同时报告实际质量漂移和物理/修正能量。
MBE 和 PFC 的独立三维绘图任务会在各自结果目录另存 `coarsening_3d.pdf`，其中的等值面水平固定为每条轨迹首个已保存体数据的均值。
原有 `coarsening.pdf` 保留中心切片和统计图。

## 实现验证与运行范围

`tests/check_literature.py` 使用明确缩小的开发网格/步数生成实际计算数据，
覆盖文献初值/源项、代数目标、三种方法、参考解接口、相同步长续算、变步长启动及断点恢复。
还在512²的真实E1网格上执行有限步数的刚性残差检查。
测试还用精确历史层检查 BE/BDF2 的局部一致性及其随时间步缩小的一阶/二阶变化。
这些检查数据位于 `build/literature_validation`，完整文献精度序列、参考轨迹与长期粗化由用户手动启动。
原版本的源码与任务配置备份在 `build/before_literature_revision`。
