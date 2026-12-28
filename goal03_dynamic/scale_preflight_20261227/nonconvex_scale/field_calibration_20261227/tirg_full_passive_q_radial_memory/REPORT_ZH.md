# 真原 M1 全被动 Q 压缩：固定 h 的功率探测 retardation 统一界

相对先前只在低场 clamped x=0 的 safe high force memory，本推导保留完整低变量的真实 Gibbs 分布，不把压缩 Q 演化等同于 clamped high Markov semigroup。适用于原 physical normalized passive reference (active weak 展开的被动基点)，仍不是有限真 active ρ 的 Q gap。参数/时间保持：V=R³, ψ=X/√R, physical normalized free energy U=½〈ψ,(K′+r̃)ψ〉+ũ∫ψ⁴/24, ũ=1/3, r̃ uniformly bounded, K′=K/R²≥0。工程时间 generator L_eng=R²L_phys, L_phys=V^{-1}Δ_ψ−∇U·∇, 原帧距 h=.004。若物理采用 κ=R/3，固定常数 9 由 K′ 保留，不把 h 当固定重整化时间。

## 1. 全 Q 的实际被动 gap（不是只 clamped）

P=E_μ[·|ψ_L]，Q=1−P，high H 满足 K′_H+r̃≥c>0。给定任意 ψ_L，实际高 Gibbs Hess_y U≥c I。条件 BL/Poincaré 给每个 Qf=f：
 ||f||²_μ≤(cV)^{-1} E_μ||∇_H f||²≤c^{-1} E_μ[V^{-1}||∇f||²].
因此闭的真实 passive Dirichlet form 在 Q 上对应的 S=−Q L_eng Q（Friedrichs restriction）≥cR² I。没有要求低临界隙。Q 的正交压缩 semigroup 不需为 Markov；谱范数≤e^{−cR² t}。真实 conditional expectation 的光滑多项式截断保持 form domain；下述 Bf 可直接作为 L² 投影 QL f，压缩 form 与真实块消去相容，边界算子如需完整动态 identity 须按 form domain 解释。

## 2. 真 B=QL_eng P 对有限相机低测试的尺度

取 f 仅依赖有限 d0 个 real camera quadratures low ψ_i，或其功率、有界探测似然。其 ∇_ψ f 在条件于 ψ_L 时固定。QL_phys f 仅保留低力的高条件涨落：
 Q L_phys f=− Σ_i f_i (U_i−E_H U_i).
条件 BL 对 Σ_i f_i U_i：
 V Var_H(Σ_i f_i U_i) ≤ c^{-1} E_H ||P_H[(ũ/2) ψ² Σ_i f_i e_i]||².
这里 quadratic K′ 项对 high 导数为零; e_i 归一实 Fourier，||e_i||∞≤√2，故
 **V||Q L_phys f||² ≤ ũ² d0/(2c) E_μ[||∇_ψ f||² ∫ψ⁴].**
这是真实 low-dependent conditional force bound，未将 ψ_L 固定为零。被动 radial IBP Σψ_i U_i 的期望=N/V，K′≥0, r̃有界、ũ>0 且 Z²≤Q4=∫ψ⁴，推出
 (ũ/6) E Q4≤N/V+|r̃| E Z≤C+C√(E Q4),
从而 E Q4=O(1)，所有 R（N/V 有界）。因此仅取有限原工程相机坐标 X_i=√R ψ_i、f=F(X_i)，若实际有界 F 的工程 gradient ≤C_f（例如固定方差的单帧 Gaussian detector likelihood 除以峰值，或有界噪声测量的光滑 test，需按真实 noise 参数定价），则
 ||Bf||²=R⁴||Q L_phys f||²≤C R⁴/V·R C_f²=C R² C_f².
若 C_f 随 R 改变，原样保留；不能把 normalized SNR 自动当成固定工程噪声。对未截断 powers，使用明确的 E||∇_ψ f||²Q4 而不是假设常数。

## 3. 全被动实际压缩 memory：瞬时与迟滞严格分离

对上述 f,g，
 K_fg(t)=〈Bf,e^{−tS}Bg〉_μ。
由正交压缩谱隙，
 |K_fg(t)|≤C R² C_f C_g e^{−cR² t}.
因而 
 ∫₀∞ |K_fg(t)|dt ≤C C_f C_g,
 **∫₀∞ t |K_fg(t)|dt ≤C R^{-2} C_f C_g**,
 ∫_h∞ |K_fg(t)|dt ≤C C_f C_g e^{−cR² h}.
这是固定 h 下真实**全被动 Q**的第一时间矩衰减，既包含 low feedback through QLQ，也不要求一个 fixed low trajectory。零阶积分未获 R^{-2}：工程相机导数与 R² 扩散尺度正好可吃掉 clamped memory 的朴素高动量收益。故不能直接把先前 normalized clamped covariance R^{-2} 改称原 B/A 观测 information R^{-2}。

零阶 M0=B* S^{-1} B 自伴非负，reversible instantaneous Schur contribution；带方向的跨测试 K_fg 对 f,g 交换对称。若低时变测试有已证 Lipschitz-in-time engineering derivative norm，delay 误差可由第一矩界定 O(R^-2)；没有此低导数定价就不许取 Markov 近似。注意 S 是全 Q 压缩，不等同于 clamped semigroup。

## 4. 对实际奇偶 mixed source 的遗漏条件

在真实主动参考 ρ_s，conditional high Gibbs convexity 不再自动成立，本定理不能照搬。即使在弱物理源展开的被动基点，active skew Q A Q 进入 S^{-1}A S^{-1} 的达到方向，端点耦合也变化。需要证明具体物理 Riesz/Schur source 的 relative sector 与 sign cancellation；对原 b,c radial test，以下是真正遗漏的有号交叉：
 〈S^{-1}Bf, (Q A Q) S^{-1}Bg〉
以及 P/Q 的 source coupling 及 stationary derivative。单独高 gap/gradient positivity 无法保证 ≤Jp。只有已证 full passive instantaneous memory 是 reversible，retardation 的一阶时间价格 R^-2；这是比 clamped x=0 力相关更接近实际整段 generator 的结果，而非 active uniform Gate D。下一步针对以上 signed cross 与切向 conditional radial source、真实静态/active density transfer。未增加物理积分，不更改 Gate D。
