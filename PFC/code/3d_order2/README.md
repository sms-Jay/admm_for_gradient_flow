# 三维 PFC：二阶凸分裂

目录结构与一阶 PFC、MBE 保持一致：include / src / configs / experiments / matlab / tests。
使用周期均匀网格，hx=hy=hz；C++ 计算，MATLAB R2026b 绘图。

## 时间格式与公共目标

记 K=-Delta_h、A=(I-K)^2、s=M*tau。首步使用一阶 BE 凸分裂；从第二步开始：

```text
(3*u_new - 4*u_n + u_nm1)/(2*s)
  = -K[ A*u_new + u_new^3 - epsilon*(2*u_n-u_nm1)
        + eta*K*(u_new-u_n) ] + source/M,
eta = stabilization_sigma * epsilon^2 * s.
```

默认 stabilization_sigma=1/8，配置要求不小于保证修正能量估计的充分下界1/16。
仅支持等步长，T 必须是 tau 的整数倍；time_scheme=bdf2_cs_stabilized，startup=be_cs。

三个求解器共用 StepTarget 中的目标，非零频率二次型为
q=3/(2*s*kappa)+(1-kappa)^2+eta*kappa。没有在各求解器内分别重写时间公式。

| 文件 | 职责 |
|---|---|
| Config.h / Config.cpp | 参数、时间格式与有效性检查 |
| StepTarget.h / StepTarget.cpp | BE/BDF2 目标、两层冻结历史、FFT 线性求解、残差和能量证书 |
| FFTSolver.h | 完整复数 FFT、可复用线程缓存；沿用一阶实现 |
| NonlinearSolver.cpp | 并行逐点求解 v^3+rho*v=rho*u+lambda |
| ADMMSolver.cpp | ADMM 与可选 ADMM-S |
| PSDSolver.cpp | 同一目标上的预条件最速下降 |
| lineSearch.cpp | 目标函数的一维四次多项式搜索 |
| main.cpp | 初值、连续时间制造源、历史轮换、输出与续算 |
| experiments/run_experiment.ps1 | 列出、构建、手动运行实验 |
| matlab/plot_pfc_experiments.m | 图表与 TXT 汇总，仅读取已保存数据 |

Grid、并行工具复用 MBE/code/3d_order1。二维积分用单元面积、三维用单元体积；
FFT 采用差分算子特征值，正变换不归一化，逆变换逐方向归一化。
仅 u 固定均值，v 和未缩放 lambda 属于完整标量空间，不使用 MBE 的多分量梯度分裂。

ADMM-S 每个物理时间步先进行一轮普通 ADMM，随后同步插值 u、频谱和 lambda。
PSD 每层固定 gamma=3*mean((u_n)^2)，方向零均值，使用正半轴搜索。
BE 与 BDF2 的符号和分母分别缓存；历史频谱在匹配时复用。近端和搜索沿用一阶的并行核，
数组及 FFT 工作区在构造时分配，内层不逐轮创建场数组。默认线程上限16。

## 残差与能量

共同停止量是投影优化残差 Pi0(Q*u-b+u^3)，最后独立重算，另外检查质量和能量证书。
物理残差使用原 PDE 的时间单位，满足 Rphys=M*K*Ropt；不与优化残差共用数值阈值。

保留物理能量 E，新增修正能量
Etilde=E+||u_new-u_n||_-1^2/(4*s)+epsilon*||u_new-u_n||_h^2/2。
第0层写 NaN，第1层输出修正能量但按 BE 证书验收，之后按 BDF2 证书验收。
证书包含独立优化残差做功和制造源做功；不要求二阶物理能量每步单调。
制造源来自半离散连续时间 PFC，不掺入 BDF2 差商或稳定项。

## 手动运行

VS Code 打开 H:\phd\research\phase_filed，选择“终端 → 运行任务”：

- PFC 3D order2: list experiments
- PFC 3D order2: smoke C++ solve
- PFC 3D order2: run C++ experiments
- PFC 3D order2: plot saved results
- PFC 3D order2: plot smoke results

运行类别为 accuracy、efficiency、coarsening、all。程序为 PFC/build/3d_order2/pfc3d_order2.exe，
支持 --config PFC/code/3d_order2/configs/default.cfg 和 --key value 覆盖。
method=ADMM 关闭搜索，ADMM_J 开启搜索，PSD 使用 PSD。
rho=1 是当前基准参数，不是已经确定的最优值。

accuracy：半离散制造解，真实 BE 启动，时间步长连续减半；只用 ADMM。
efficiency：先由普通 ADMM 生成共同 u1，再用同一 u0、u1 比较第二物理步的三个求解器。
第二步单独统计，同时保留含 BE 启动的全程耗时；相同步长的速度不等同于相同时间误差的效率。
coarsening：固定六个周期随机模态，种子20261117，tau=0.1、T=20，
epsilon=0.15/0.25/0.35，使用 ADMM-S。初场与一阶一致。

## 输出与恢复

正式结果在 `PFC/doc/3d_order2/results/runs/算例名`，快速检查在 `PFC/doc/3d_order2/checks/smoke_suite`。
精度实验保留 diagnostics.csv、results.txt 两个文件；效率实验额外保留第二步的
inner_history.csv；粗化实验额外保留 fields.bin，只保存 t=0、1、10、T（区间内且落在时间网格上的时刻）。
results.txt 同时保存参数与统计，不再另存 config_used.cfg。
diagnostics.csv 保留作图和统计所需的时间序列，精度表、拟合结果汇总到根目录 results.txt。
运行期间保留一个 checkpoint.bin 用于恢复，成功完成且写完报告后自动删除。
MATLAB 输出 accuracy.pdf、efficiency.pdf、coarsening.pdf，风格沿用一阶，
包括二阶参考线、残差及全部有限正点的拟合、残差随耗时变化、密度场、
物理能量、修正能量、证书和质量误差；不添加 FFT count 比较。
`coarsening.pdf` 按保存的时刻直接读取中心切片。`coarsening_3d.pdf` 用首帧均值作为固定密度等值面水平，每次只从 `fields.bin` 读取当前快照的体数据。

求解耗时是墙钟时间，包含目标装配和独立验收；observer 输出时间另列。
检查点保存两层已接受解、步号、乘子与热启动状态、累计统计及完整配置签名。
v 每轮重算，不需要恢复旧 v；FFT 缓存恢复时重建。
一阶检查点不能直接用于二阶。失败候选不轮换历史。

已完成实验不再保留续算检查点；未完成实验可恢复。
--stop_after_step N 可在接受第 N 步后保存检查点并暂停；用相同配置加 --resume true 续算。
stop_after_step 是本次进程控制参数，不进入配置签名。续算会截去检查点后的旧记录。
改变参数需使用新的输出目录，已完成的批量算例自动跳过。

## 开发检查与尚未运行的项目

已检查：BE 启动回归、独立稠密质量约束 KKT 与 FFT 对比、非单位迁移率及非零源、
目标方向导数和线搜索多项式、PSD 方向、优化／物理残差关系、三求解器解一致性、
常数状态、质量及能量证书、串并行核一致性。

真实 BE 启动的制造解检查：tau=0.05/0.025/0.0125，L2 误差为 4.86638e-4 / 1.24445e-4 / 3.13928e-5，
误差比为 3.9105 / 3.9641；内层容差再收紧10倍后结果基本不变。
三个求解器分别在启动步后及 BDF2 第3步后恢复，最终场和非计时诊断与连续运行逐项一致。
这些是小规模开发检查，不是正式效率结论。

正式精度表、网格／步长效率扫描、长时形貌、最优 rho、相近误差的一／二阶成本比较
仍由用户手动运行和分析。本版不新增空间阶配置，不修改一阶 PFC 或已有 MBE 数值代码。

已通过 MATLAB R2026b 小数据绘图检查（精度、效率、演化及能量图）。
