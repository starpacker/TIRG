# F 独立机制 02 — 完全时间可逆的读数竟可唯一确定隐藏耗散：约束逆问题的精确最优值

原 roadmap §5.2 的可辨识性问题：给定实际观测路径律 Q，在先冻结物理模型类 ℳ 下求 σ_min(Q;ℳ)。这里给原真实 interacting M2 一个紧的非平凡答案。与 F 的 M3 独立确认分开； no new physical samples。物理反演保持 g/全部坐标偶。已知 H、热浴 T_b、Γ、实空间拓扑度量；H 为真实 O(2) 对称相互作用 quartic Hamiltonian。令实际非保守矩阵 K=J⊗A，其中 A=gB 对称（若原 B 已冻结，未知只有 g；也讨论未知 A 的扩大约束类）。

## 1. 全历史完全不可见，却能从时间偶曲率读到不可逆电流

真实 Gibbs μ 与 A 无关。生成元 L=S+𝒜，S=−Γ∇H·∇+ΓT_bΔ 对称，𝒜=(K∇H)·∇ 反对称于 L²(μ)。对任意实 f=w·φ1−Ew·φ1（只读 even 分量），定义真实 stationary autocov C_f(t)=<f,P_t f>_μ。真实 quartic H 提供求导域、多项式矩，故
    C_f'(0+) = <f,L f> = −ΓT_b||w||²,
    C_f''(0+) = <L* f,L f> = ||Sf||²−||𝒜 f||².       (1)
后式只用 S* =S、𝒜* =−𝒜，两个交叉项在实内积精确抵消；不是近似可逆关系。定义
    M=E[(∇_1 H)(∇_1 H)^T] = E[(∇_2 H)(∇_2 H)^T]
      =T_b E Hess_11 H,      E[(∇_1 H)(∇_2 H)^T]=0.
来自 O(2) 与 Gibbs 分部，M≻0：对任意 w≠0，若 w·∇_1H 几乎处处零则 H 在这一无限平移方向上不 confining，矛盾。令 Q_A=A M A（PSD）。则
    d(w):= Γ² w^T M w−C_f''(0+) = w^T Q_A w.          (2)
全变量的物理总路径 EPR
    σ= (Γ T_b)^−1 E||K∇H||²
      = 2/(ΓT_b) tr(Q_A).                             (3)
此前 E 已证明全部 φ1 的真实完整任意历史 forward/reverse KL=0，因为 internal reflection 使 P^rev=R_*P。然而 (1)–(3) 表明**观测路径完全时间反演可逆，并不意味着在已知模型类中不可推断实际耗散**。可逆观测的 time-even covariance 曲率已含有驱动强度信息。

## 2. 三种严格的 constrained optimum，明确哪些使用整个观测律

(A) 原冻结 B 已知、g 未知（含 ±g）。只需一个 w 满足 Bw≠0：
    g² = [Γ² w^T M w−C_f''(0+)] / [w^T B M B w].
整个 Q 的兼容模型必有相同 g²；反射使 ±g 确实给同一完整 even observation law；所以
    σ_min(Q;ℳ)=σ_max(Q;ℳ)=2 tr(BMB)/(ΓT_b) * g².
这是原完整路径兼容类的真正最优值。已知拓扑、H、热浴、允许驱动矩阵形状而仅 g 未知；没有偷把未知耗散直接写进先验，因为 g 的大小由实际 even covariance 辨识。若 Bw=0 则此单 mode 曲率无信息，不声称有正下界。

(B) 扩大约束类允许 A 为未知对称矩阵（不固定 B 或 g），但读出全部 φ1 的时序。对空间任意 orthonormal basis e_i，累加 (2) 就直接得到
    σ_min(Q;ℳ)=σ_max(Q;ℳ)
       = 2/(ΓT_b) Σ_i [Γ² e_i^T M e_i − C_{φ1,i}''(0+)].       (4)
原实际 generating model 属于 ℳ，故兼容类非空。任何兼容模型的完整观测 law 同，所以右侧相同，给 inf=sup。无须识别 A 的符号或特征方向。若只有单个二阶矩路径统计且模型类放任额外隐藏自由度，此结论当然不成立。

(C) 对部分 even 空间模式，C 为 p×d orthonormal rows，观测其 covariance 的完整曲率 quadratic form H_c=C Q_A C^T（从 (2) 用极化，不要求每个模式独立）。由于 Q_A PSD，
    σ ≥ 2 tr(H_c)/(ΓT_b).
在仅给**曲率矩阵**、允许任意对称 A（含仅支撑 observed subspace）的限制类中，此下界精确 sharp：写 M_c=C M C^T，取
    A_s=M_c^(-1/2) (M_c^(1/2) H_c M_c^(1/2))^(1/2) M_c^(-1/2),
    A=C^T A_s C.
则 A 对称，C A M A C^T=A_s M_c A_s=H_c 且 tr(Q_A)=tr(H_c)，达到 bound。PSD 主平方根在 H_c singular 时仍存在。若拓扑先验不允许这个支持，则只能称 lower bound。若给的是整个 partial path law Q 而非 curvature summary，这个构造未保证复现所有多时律，因此也不能冒充 full-Q tightness。无额外矩阵幅度上界时，可在正交未观测空间添加任意大对称 drive 而保留相同 H_c，使仅曲率约束的 EPR 上界无限；全路径兼容上界不据此断言。

## 3. 有限时滞、固定已校准噪声下的严格误差包围

以原 even readout Y(t)=f(X_t)+独立 Gaussian noise；对于 h>0 lagged covariance 恰为真 C_f(h)，在 t=0 减去已知噪声方差。C_f'(0+)=−ΓT_b||w||² 已知。给固定先验 |g|≤Gmax、B 已知，M_3≥sup_{|g|≤Gmax} ||L* f||₂||L² f||₂（有限、可用已知真 Gibbs polynomial moments 算），因 L² contraction 有 |C_f'''(t)|≤M_3，故
    ĉ_h = 2[C_f(h)−C_f(0)+h ΓT_b||w||²]/h²
    |ĉ_h−C_f''(0+)|≤M_3 h/3.
若 C(0),C(h) 的数值/统计绝对误差 ≤ε_0,ε_h，再加 2(ε_0+ε_h)/h²，合称 Δ_h。则可严格把 g² 夹在
    [ (Γ² w^T M w−ĉ_h−Δ_h)/(w^TBMBw),
      (Γ² w^T M w−ĉ_h+Δ_h)/(w^TBMBw) ] ∩[0,Gmax²].
乘以已知 EPR coefficient 得可证耗散区间。这一误差清楚显示 h 太小会放大测量方差、h 太大有 curvature bias。不给定实际置信 ε 就不声称实验测到了耗散；原 M2 反射盲道仍完全 zero observable KL。

## 4. 无先验时的严格 no-go；与既有曲率 EPR 的区别

不约束 microscopic model，任何 reversible observed path 可在允许非 Markov equilibrium-like model 中自洽实现，或把观测 process 自身视为已可逆 path；不能推出普适正隐藏熵下界。允许独立不被观察的 driven cycles，可保持完全相同 Q 并任意增加 total EPR；不存在一般有限普适上界。上面的 exact tightness 只针对指定 interacting M2 约束类。

已有非可逆 Langevin S/A 生成元分解（[Duncan, Lelièvre, Pavliotis, J Stat Phys 2016](https://doi.org/10.1007/s10955-016-1491-2)）与 variance sum rule 的 position-correlation curvature EPR 公式（[Di Terlizzi, Baiesi, Ritort 2024](https://arxiv.org/abs/2403.10442)）意味着不能宣称普适的新曲率 EPR 定律。这里的明确增量是：在同一个真实 interacting reflection-blind 测量中，观测完整 time-reversal KL 严格零，仍在**指定已知模型约束**下证明 full-path constrained entropy inf=sup，或对 partial curvature summary 给达到下界的显式矩阵。这是模型依赖可辨识性定理，不被用作 C1/C2 真临界结果。仍需完整查新，不能承诺期刊等级。