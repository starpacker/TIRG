# 真实低 Fourier 模态的归一化高矩：边缘 stationary flux、条件斜率与具体欠款

原真实相互作用 sharp Fourier Galerkin，固定物理驱动与五帧，不假定 actual Gibbs，不引入额外采样。目标是协作者 Gaussian binning 或 root angular/smooth-characteristic 精确约化所需的实际 whitened readout 每固定阶矩仅次幂增长，而非全场 radial moment 的粗界。

## 1. 精确一维平方半径 stationary equation

实际实正交 Fourier cosine/sine 坐标 q1,q2 噪声各 sqrt(2)dW，complex X_k=(q1+iq2)/sqrt(2)，非零 k；所以 E|dX_k|²=2dt，Z=Σ|X_q|² 是全场实坐标 squared norm。设 S=|X_k|²=(q1²+q2²)/2。实际 Itô 生成算符对 f(S):
 Lf=2S f'' +(2+2Re(conj X_k b_k)) f'.
真实稳态平移不变，非零 k 的复位相均匀。定义
 λ(S)=−E[Re(conj X_k b_k)|S]/S, S>0.
边缘密度 w(S) smooth positive on S>0。真实 stationary radial flux
 (2S w)'=(2−2Sλ)w
because stationary disc probabilities constant; equivalent integrate marginal Fokker-Planck over disc, no radial flux. At origin marginal density smooth, no mass point, constant zero. Thus exact
 **w'(S)=−λ(S) w(S).**
Stationarity also gives E[S λ(S)]=1. This is actual forward drift conditional expectation, not full drift −∇U assumption. Reflection makes conditional mean radial; otherwise tangential part still drops exactly. Processes not assumed detailed balance, low marginal radial flux nonetheless zero.

## 2. Dimension-independent relative moment criterion (absolute mass not required)

Let P=ES>0. If λ is nondecreasing on [0,∞), w is log concave on S, regardless of sign of λ at 0: effective mass may be negative. Survival H(t)=P(S>t) has increasing hazard since H(t)/w(t)=∫_0∞w(t+u)/w(t)du decreases. Hence H(s+t)/H(s)≤H(t), mean residual life ∫_s∞H(t)dt≤P H(s). By integrating against n s^(n−1) and Tonelli, E S^(n+1)≤(n+1)P E S^n. Induction:
 **E S^n≤n! P^n.**
Thus normalized all fixed moments bounded even if actual marginal mean scale unknown. No positive mass gap assumption.

Robust weaker criterion: for all 0<s1≤s2, λ(s2)≥λ(s1)−ε/P, where ε<log4/8≈.1732868 fixed. Markov gives ∫_0^(2P)w≥1/2, pick t1 in [0,2P] with w(t1)≥1/(4P); also ∫_(4P)^(8P)w≤1/4, pick t2 in [4P,8P] with w(t2)≤1/(16P). Continuous density, endpoints by limit if required. Integrating −(log w)'=λ over [t1,t2] yields λ at some τ≤t2 at least log4/(8P). Then for all S≥t2, λ(S)≥c/P, c=log4/8−ε>0. For u≥0,
 w(S+u)≤e^(−cu/P)w(S), hence H(S+u)≤e^(−cu/P)H(S).
Because t2≤8P, S/P is stochastically dominated by 8+Exp(rate c) (survival trivial below8). Exact normalized moment bound:
 **E[(S/P)^n]≤Σ_(j=0)^n binom(n,j) 8^(n−j) j! c^(−j).**
This sufficient bound is uniform for every fixed n if ε kept independent of R. Alternatively direct tail density w(S)≤(16P)^−1 e^(−c(S−t2)/P) for S≥t2. No log-concavity assumed in robust criterion and no separate variance lower needed after normalization.

For each physical camera k, if detector noise complex variance ν_k satisfies P_k/ν_k≤ξ^{o(1)} (matched SNR), then E|Y_k/sqrt(ν_k)|^m≤C_m(1+(P_k/ν_k)^(m/2))=ξ^{o(1)}; real noise whitening differs by fixed sqrt2 coordinate convention. At fixed 3 complex modes ×5 frames, Minkowski/Hölder controls joint ||Y||^m with same exponent independent of cross-time correlations. This pays exactly collaborator all-order moment assumption if physical λ bound is established. Does not prove finite positive arrow power exponent or relative Λ_h.

## 3. True conditional hidden force expansion and derivative

Write x=X_k=t e^(iθ), φ=x e_k+bar x e_−k+y, y excludes ±k but retains all other true modes (including k=0). Define all missing shifted modes beyond physical cutoff exactly zero. Fourier derivatives use actual K_k=9|k|², b_k=−(K_k+r)x−(u/6)(φ³)_k+g(|∇φ|²)_k for nonzero k (H feeds zero mode only). Exact algebra:
 (φ³)_k=3|x|²x+3x Z_y+3bar x(y²)_{2k}+3bar x² y_{3k}+(y³)_k,
 (|∇φ|²)_k=4 K_k bar x y_{2k}+(|∇y|²)_k,
where Z_y=∫y². Translate phase to x=t real; conditional hidden law at this x is actual law modulo translation; neutral harmonics correspond to Re[e^(−niθ) y_(nk)] etc. Then
 λ(t²)=K_k+r+u/2[t²+E(Z_y+Re(y²)_{2k}+t Re y_{3k}|x=t)]
       +u/(6t)E[Re(y³)_k|x=t]
       −g[4K_k E(Re y_{2k}|x=t)+(1/t)E(Re(|∇y|²)_k|x=t)].
Thus bare mass K+r is irrelevant to slope; unknown **conditional** renormalized hidden mass plus phase terms determine actual radial marginal. Cannot replace E Z_y|x by unconditional EZ or assumed Gaussian Hartree.

Let β(t,y)=Re b_k(x=t,y), χ(t,y)=∂_t log ρ(y|x=t), conditional score mean0. Actual fixed-R smoothness and true tails justify differentiation for t>0 or via distributions, with conditional β/score product integrability (not assumed uniformly R). Because
 2S λ'(S) = E[β/t−∂_t β|x=t]−Cov(β,χ|x=t),
the DIRECT derivative cancels all K+r, Z_y linear term, phase quadratic (y²)_{2k}, and active linear harmonics y_{2k}. Exact:
 **2S λ'(S)=u S+(u/2)t E Re y_{3k}−u/(6t) E Re(y³)_k
                      +g/t E Re(|∇y|²)_k−Cov(β,χ|x=t).**
All conditional expectations at x=t. The massive high-mass conditional response only survives in true conditional score covariance (including physical hidden readjustment); hence ordinary unconditional mass cancellation alone does not establish slope.

A concrete sufficient projected physical inequality is
 Cov(β,χ)+(u/(6t))E Re(y³)_k−(u/2)t E Re y_{3k}−(g/t)E Re(|∇y|²)_k ≤uS+2S e_R(S)
with e_R≥0 and ∫_0∞ e_R(S)dS≤ε/P (or simply sup_{S1<S2}∫_(S1)^(S2) negative slope ≤ε/P). Then robust all moments follow. This is a sufficient condition on actual conditional response, not an assumption equivalent to desired scale of posterior or moments. Stronger nonnegative slope corresponds e_R=0.

## 4. What existing actual estimates can and cannot pay

Global true EZ^m=O(R^m), E||Pφ³||²=O(R³), EQ^(3/2)=O(R³), E||b||²=O(R⁵) and total Fisher identity I(ρ)=Tr K+rN+(uN/2)EZ=O(R⁵) known from previous actual stationary moments (u=O(R),g=O(R^(−1/2))). These imply integrated conditional score variance ∫w Eχ²≤2 I(ρ) (factor2 since real complex x=t corresponds q1=√2 t, phase-average radial projection; variance decomposes marginal + conditional Fisher), and ∫w Eβ²≤E||b||² up to normalization. Thus ∫w |Cov(β,χ)|≤O(R⁵). This is an actual finite weighted bound but far too weak: robust condition needs unweighted variation ∫[negative slope] dS≤ε/P. Even on selected normalized typical intervals there is no existing relative marginal density bound enabling upgrade. Near S=0 terms individually 1/t require actual phase-conditioned regularity; translation forces odd charged mean zero at t=0 but does not pay R-uniform derivative coefficient. Pointwise estimates from global moments are illegal. Direct hidden cubic/active coefficients satisfy weighted L² from prior E Q^(3/2), E Z etc, not sign/conditional variation. In fact signed actual y³ and high-high→k gradient source may dominate low nonlinear response; total charge selection does not forbid q+l=k with q≈−l. Broad true UV energy lower O(R) establishes high mass contributes at order R², not its variation with a fixed low amplitude. Existing actual R3 global contraction and conditional passive high gap neither imply actual conditional high-mode density response at negative r, nor moment uniform over R.

Thus the slope equation isolates a nontrivial specific missing physics: quantitative conditional high-mode susceptibility to low amplitude, or an alternative signed compensation with the three hidden phase residuals, sufficient in normalized negative variation. No derivation from current true inequalities closes it; no claims of log-concavity or uniform whitened moments. K_*²/(1+B*) and Gate D still open. Zero new physical sampling.
