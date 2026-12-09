# 二维 PFC：一阶凸分裂

本目录沿用 MBE 的 include / src / configs / experiments / matlab / tests 结构。
实现标准守恒 PFC，周期边界，hx=hy，固定正迁移率。

模型：u_t = M Delta_h mu；mu = (I + Delta_h)^2 u + u^3 - pfc_epsilon u。
当前仅实现一阶 BE 凸分裂。二阶扩展尚未接入。

## 求解器与文件

| 文件 | 职责 |
|---|---|
| Config.h / Config.cpp | 独立的 PFC 参数与输入检查 |
| FFTSolver.h | 从 MBE 提取的完整复数 FFT、线程缓存与实值共轭对称处理 |
| StepTarget.h / StepTarget.cpp | 固定质量目标、差分符号、FFT 子问题、两类残差、能量证书 |
| NonlinearSolver.cpp | 并行带符号标量四次势近端 |
| ADMMSolver.cpp | ADMM 与可选 ADMM-S，固定每层 rho，首轮普通 ADMM |
| PSDSolver.cpp | 相同目标上的 PSD，冻结 gamma，正半轴搜索 |
| lineSearch.cpp | 沿用 MBE 的受限四次目标搜索和 PSD 三次导数求根 |
| main.cpp | 初值、制造源、时间循环、输出和检查点 |
| experiments/run_experiment.ps1 | 实验列表、构建、手动批量运行和续算 |
| matlab/plot_pfc_experiments.m | MATLAB R2026b 绘图及汇总 TXT |

Grid.cpp、Grid.h、Parallel.h 通过 CMake 复用同级 MBE/code/2d_order1 的代码。
PFC 不分配四分量辅助变量，也不改变原 MBE 求解器。
移动项目后可用 CMake 变量 MBE_2D_ROOT 指定位置。
FFT 使用差分特征值，未采用连续谱波数替代。

## 手动运行

VS Code 打开 H:\phd\research\phase_filed，选择“终端 → 运行任务”：

- PFC 2D order1: list experiments
- PFC 2D order1: smoke C++ solve
- PFC 2D order1: run C++ experiments
- PFC 2D order1: plot saved results
- PFC 2D order1: plot smoke results

实验类别为 accuracy、efficiency、coarsening、all。
正式实验由用户手动启动；开发验证不代表已完成这些正式配置。

独立可执行程序支持 --config PFC/code/2d_order1/configs/default.cfg，其后使用 --key value 覆盖。
method=ADMM 关闭搜索，method=ADMM_J 开启搜索，method=PSD 使用 PSD。
默认 rho=1 是调试基准，不是已确定的最优值。

## 数学与实现约定

- K_h=-Delta_h；内积含单元面积 h²；H^{-1} 范数通过零频为零的 Poisson 伪逆计算。
- 仅 u 固定初始均值，v 和未缩放 lambda 不投影、不截断。
- ADMM 更新次序为 v → u → lambda，Search 同步插值 u、uhat 和 lambda。
- 正 FFT 不归一化，逆 FFT 按每个方向归一化；u 的零频明确设置为 Nx*Ny*mean。
- 三种求解器均以投影优化残差的同一绝对／相对标准停止，最后独立重算 Q*u、
  物理残差、质量和有限精度能量证书。失败候选不会覆盖已接受时间层。
- PDE 残差使用物理时间单位；与优化残差满足 Rphys=M*K_h*Ropt，二者不共用数值容差。
- PSD 每层冻结 gamma=3*mean((u^n)^2)，方向零均值，正半轴搜索。
- 求解耗时包括目标装配、observer 和最终独立核验；三种方法使用同样记录策略。
  不在用户图表中比较 FFT count。
- OpenMP 线程上限默认16；沿用 MBE 对小数组减少线程数的策略。

## 初值与实验

smooth 使用最接近优选波数1的整数周期余弦模态；
random_modes 使用固定的六个周期 Fourier 模态和固定种子（mt19937_64），
不同网格复用相同物理模态和系数，网格不足以分辨时明确报错。
仅初始采样校正均值，时间演化不靠反复减均值掩盖质量误差。

accuracy 是固定网格的半离散制造解时间阶测试，初场和零均值源同时使用 mms。
本版尚未配置独立空间收敛阶实验。

efficiency 将 frozen_target=true，先由普通 ADMM 生成相同第一步历史，
再让被比较方法从该历史开始求解第二步。汇总只统计第二步，避免把不同轨迹当成
同一个优化目标。rho 固定1，之后再进行参数选择。

coarsening 是自设随机模态演化起点，默认 T=20、tau=0.1，
epsilon=0.15/0.25/0.35。该初值不声称复现特定文献晶核实验。

## 输出和续算

正式批量输出在 PFC/doc/2d_order1/results/runs/算例名；快速检查输出在 PFC/doc/2d_order1/checks/smoke_suite。
每次运行保留配置、diagnostics.csv、第二步 inner_history.csv、fields.bin、
checkpoint.bin 和简短 results.txt。MATLAB 将实验报告汇总到根目录 results.txt，
输出 accuracy.pdf、efficiency.pdf、coarsening.pdf；不生成 CSV 精度表。
能量使用线性纵轴，密度场使用统一色阶，拟合采用全部有限正优化残差点。

快照与检查点在 snapshot_every 步及末步写入；--resume true 从最后检查点恢复，
截去其后的 CSV 和快照记录，完整核对参数签名。T 必须是 tau 的整数倍。
完成的批量算例会跳过；修改参数后应使用新的输出目录。

## 已做的开发检查与范围

小网格检查包括正负／零及极端输入近端、Poisson 逆、方向导数、
非零均值乘子下的投影线性方程、优化／物理残差关系、非单位迁移率、
常数场、三方法最终解一致性，以及制造解一阶趋势。
首次检查中 ADMM/ADMM-S/PSD 为32/16/8次迭代，质量误差约1e-16，
tau=0.1与0.05的时间误差比约1.934。这不是正式性能结论。
并行核与串行核的一致性另作小规模检查。

正式精度表、网格／步长效率扫描、长时形貌和最优 rho 尚需运行实验。
