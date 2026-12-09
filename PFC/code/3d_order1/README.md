# 三维 PFC：一阶凸分裂

目录与二维 PFC 对齐：include、src、configs、experiments、matlab、tests。
标准守恒 PFC 的时间离散、ADMM、ADMM-S 和 PSD 与二维版本相同。
三维实现使用周期笛卡尔网格，h=Lx/Nx=Ly/Ny=Lz/Nz。

## 与二维代码的对应关系

| 模块 | 三维变化 |
|---|---|
| Config | 新增 nz、lz，参数校验和检查点签名包含第三方向 |
| Grid | 直接复用 MBE/code/3d_order1 的七点负 Laplace、内积、并行工具 |
| FFTSolver | 三方向 FFT；存储顺序为 (i*Ny+j)*Nz+k，z 连续 |
| StepTarget | kappa 含三个正弦平方；积分、范数、Parseval 权重使用 h³ |
| ADMMSolver | 仍然是标量 u=v；搜索系数和 KKT 范数使用体积权重 |
| PSDSolver | gamma=3*mean((u^n)^2)，平均值按三维区域体积计算 |
| NonlinearSolver、lineSearch | 与二维采用相同的标量近端和搜索算法 |
| main | 三维初值、制造解、体快照、检查点和时间推进 |
| MATLAB | 按 Ny×Nx×Nz 读取，绘制 z=Lz/2 切片，统一色阶 |

正 FFT 不归一化；逆 FFT 按三个方向归一化。
密度零频固定为 Nx*Ny*Nz*mean；PSD 方向零频为零。
三维 PFC 不需要 MBE 的六分量辅助变量；v 和 lambda 都是完整标量场。
只有 u 固定质量，不能对 lambda 去均值。

每层先冻结公共目标，再调用选定方法。三种方法使用相同优化残差容差；
接受前独立验证优化残差、物理残差、质量及 H^{-1} 能量证书。
Search 每层先执行一轮普通 ADMM，再联合插值 u、频域 u 和未缩放 lambda。
线搜索通过已缓存的完整频谱计算二次型，不额外调用 FFT。

## 手动启动

VS Code 打开 H:\phd\research\phase_filed，运行任务：

- PFC 3D order1: list experiments
- PFC 3D order1: smoke C++ solve
- PFC 3D order1: run C++ experiments
- PFC 3D order1: plot saved results
- PFC 3D order1: plot smoke results

运行任务会编译 Release 程序 pfc3d.exe，并将 OpenMP 线程上限设为16。
与 MBE 一致，小数组会减少线程数。MATLAB R2026b 只负责读取结果与绘图。

直接运行可执行程序时，可用 --config PFC/code/3d_order1/configs/default.cfg，并用 --key value 覆盖参数。
method=ADMM、ADMM_J、PSD 分别对应普通 ADMM、带搜索 ADMM、PSD。
默认 rho=1 是初始调试值，尚未进行最优参数选择。

## 已配置实验

| 类别 | 配置 |
|---|---|
| smoke | 8³、三种求解器、两个物理时间步 |
| accuracy | 16³、T=1、20/40/80/160步，三维半离散制造解 |
| efficiency | 32³/48³/64³，tau=0.1/0.5/1，三种求解器 |
| coarsening | 64³、(0,16pi)³、tau=0.1、T=20、epsilon=0.15/0.25/0.35 |

效率测试先由普通 ADMM 生成相同第一步历史，再比较第二个冻结时间步。
计时包括目标装配和最终独立核验；报告和图表不比较 FFT count。

制造解为 mean+amplitude*cos(t)*sin(2pi*x/Lx)*sin(2pi*y/Ly)*sin(2pi*z/Lz)，
源项由半离散 PFC 方程计算，不添加时间格式误差补偿。
本版精度实验是时间阶验证，尚未配置独立空间阶测试。

smooth 使用三个方向的周期余弦；random_modes 使用固定种子和六个周期 Fourier 模态，
其中包括 z 方向及混合模态，跨网格复用相同物理初值。
仅初始采样校正均值；演化时通过零频约束保持质量。

## 数据与绘图

正式实验在 PFC/doc/3d_order1/results/runs/算例名，快速检查在 PFC/doc/3d_order1/checks/smoke_suite/runs/算例名。
输出与二维对应：config_used.cfg、diagnostics.csv、inner_history.csv、
fields.bin、checkpoint.bin、results.txt。
快照保存完整三维密度，MATLAB 默认展示中平面；偶数 Nz 对相邻两层线性插值，
奇数 Nz 直接取中心层。初值和演化使用相同色阶，能量采用线性纵轴。

快照文件标识为 PFC3FD1，检查点标识为 PFC3BE1，与二维文件明确区分。
检查点包含三维参数签名、已接受密度和乘子；--resume true 恢复后，
截去检查点之后的 CSV 和快照记录。失败候选不提交为物理时间层。
完成的批量算例会跳过；改变配置时使用新的输出目录。

## 开发验证范围

已在小网格检查三维 Poisson 逆、h³ 能量权重、方向导数、投影线性子问题、
非零均值及非单位迁移率、物理／优化残差关系、常数场、三方法最终解一致性、
非立方网格、非二次幂 FFT、并行与串行核一致性。

制造解步长序列0.05、0.025、0.0125的误差比分别约1.80、1.90，趋近一阶。
更粗的0.1与0.05误差比约1.60，尚未进入渐近区，不把这一组当成一阶验收结果。
小网格检查不等于完成正式性能比较。

正式网格／步长扫描、长时形貌及 rho 选择由用户后续手动运行。
本目录没有实现二阶时间格式。
