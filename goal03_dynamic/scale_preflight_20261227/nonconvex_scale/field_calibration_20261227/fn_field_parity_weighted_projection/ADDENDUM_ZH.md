# 真 physical parity mixed current 的 weighted odd-current projection 与径向无损失行界

独立 addendum，不改已封存 radial/endpoint-detector theorem。原 actual calibrated ± active stationary ρ_±, physical Galerkin projector、相机/time/noise unchanged；0 新物理采样。目标是真 mixed Jp 结构（不是 Gaussian source，不将 β bare 代替 true odd current）。**实际有限 cutoff 的 exact identity 及部分 uniform controls；仍需真正 RG amplitude/observed lower/fixed macro time.**

记 ρ_s=(ρ_++ρ_-)/2, d=(ρ_+−ρ_-)/(ρ_++ρ_-), a=1−d²>0 pointwise, true stationary velocities v_±=b_pass±β−∇logρ_± (β含 actual uniform H), J_±=ρ_± v_±。令 ρ_s V_s=(J_++J_-)/2, ρ_s V_a=(J_+−J_-)/2。以下 δ_ρ=+ρ^-1 div(ρ·)（vector/antisymmetric form positive divergence convention）；Vs,Va 真 δρ_s 无散。μ_pass∝exp(−U) 为实际同 r,u 的 passive even Gibbs，h_s=log(ρ_s/μ_pass)。

## 1. Exact physical weighted mixed projection: no bare β residual

代数 exact:
 V_s=−∇h_s+dβ,
 V_a=β−∇d−d∇h_s.
消去裸 β，定义 w=h_s+½log a =½log(ρ_+ρ_-/μ_pass²)，得到
 **V_s=d V_a−a∇w,  δρ_s(a∇w)=δρ_s(d V_a)=V_a·∇d.**
这是真 fixed-drive physical stationary relation，无 χ2、无小 J/g approximation。对应 odd:
 V_a−d V_s=a(β−∇atanh d).
这是严格 mixed parity current 的 weighted Poisson 对偶。还可写 unweighted solenoidal P:
 V_s=P_sol^{ρ_s}(d V_a+d²∇h_s)=P_sol^{ρ_s}(d V_a−2h_s d∇d).
这里 d∇d 与 d²h_s 的 total gradients 消掉。后式无 denominator 但 h_s∇d 仍需实际规模。

### |d|→1 integrability audit

对每固定 R，真 stationary tail barrier 已证
 logρ_±=−U±χ3+χ2+O_R(||X||),
因此 log(ρ_+/ρ_-)=O_R(1+||X||³) 和
 a^-1=(ρ_++ρ_-)²/(4ρ_+ρ_-)=cosh²[½log(ρ_+/ρ_-)]≤C_R exp[C_R ||X||³].
真 ρ_s upper 是 exp(−c_R||X||⁴+C_R||X||³+...)；下一节 true stationary log-score polynomial 上界给 v_±,V_s,V_a,∇w,∇atanh d 都至多 polynomial in ||X||。故 Eρ_s [a^-q (|V_a|+|V_s|+|∇w|)^m] 对每 fixed q,m 有限；w=O_R(1+||X||⁴) 也可由真 tail sandwich。用 compact truncation 将 IBP ∫ρ_s Vs·∇w=0 及其他积分合法化，无 log-density/weight 暴露的 boundary term。**常数并非 uniform R**，所以不能用 finite-R integrability 偷换 critical scaling。

Pythagorean exact:
 **||V_s/√a||² + ||√a∇w||² = ||d V_a/√a||²**, norms in ρ_s.
即 ||Vs/√a||≤||dVa/√a||，mixed/odd weighted energy ratio ≤ E[d²|Va|²/a]/E[|Va|²/a]. 此为 *current-weighted parity amplitude*，不能把它定义为 Ising Wilson p 后 tautologically 声称 exponent。

另由 V_a−d V_s=a(β−∇atanh d) 与 Va 无散，结合 E dVa·Vs/a=E |Vs|²/a，
 ½Σ_± Eρ_±|v_±|² = Eρ_s[(|Va|²+|Vs|²−2dVa·Vs)/a]
 = **Eρ_s[(|Va|²−|Vs|²)/a]=Eρ_s β·Va ≥Eρ_s |Va|²**.
这是 physical global EPR 的 exact parity decomposition，不是 camera KL。

### Arbitrary weighted test identity — directly addresses actual camera projection

在 Hilbert L²(aρ_s), 固定 W 局部 smooth / integrable test，取 gradient projection W_grad (闭包) 并令 W⊥=W−W_grad，即 δρ_s(a W⊥)=0（若 classical ψ，δρ_s(a∇ψ)=δρ_s(a W)）。用上述 finite-R Vs/√a 与 √a∇w 的 L² 保证对闭包连续：
 **Eρ_s Vs·W = Eρ_s d Va·W⊥.**
||W⊥||_{aρ_s}≤||W||_{aρ_s}. 这比 global norm 更精确，actual observed projection 不再直接出现裸 β 或 gradient score。

根 actual short-gap theorem: S_A(Ȳ)=Γ^-1/2 Eρ_s[C_A Vs|Ȳ]，原五帧 coalescent mean detection law Ȳ；lim h→0 I_A(j,p;h)/h²=20j²p²||S_A||²；original j=p=1。任意 vector ξ(Ȳ) with ||ξ||_{L²(Ȳ)}≤1，设
 W_ξ(X)=C_A^T Γ^-1/2 E[ξ(Ȳ)|X].
则 exact
 **||S_A|| = sup_{||ξ||≤1}|Eρ_s d Va·(W_ξ)⊥|**.
因此 global upper ≤||C_A^T Γ^-1/2||op ||d Va/√a||；任一合法 ξ 的 actual signed expectation 是 observed lower witness（需 independently compute / bound sign）。并非 global d² Va² 积分已给 lower，projection 有可能完全消掉；既有 finite-R nonzero/short-time sign 不等于 uniform coefficient 或 h=.004。B odd projected norm 仍由根已有 exact sector theorem；Va global norm 不能直接替代 B observed odd norm。若想 Jp physical exponent, 需要 d and Va 的 independently matched physical amplitudes、weighted camera projection 不相消及 uniform time/whitened tails。此 identity 对完整固定 lag 不能直接替代路径动态。

## 2. True stationary log-score polynomial bound, explicit R dependence

由实际 stationary elliptic PDE Δρ−div(bρ)=0，任意正 smooth invariant ρ，f=logρ, w0=|∇f|²：
 Δf+w0−b·∇f−div b=0,
 [Δ+(2∇f−b)·∇] w0=2||Hess f||²+2∇f·Db∇f+2∇f·∇div b.
Fix X0, closed unit ball; local sup M0=||b||, M1=||Db||op, C0=|div b|, M2=||∇div b||. 若 w0≥max(16M0²,4C0)，|Δf|≥w0/2 hence Hess²≥w0²/(4N). Take η(X)=1−||X−X0||² on B1, F=η²w0 attains max interior if positive. At max ∇w0=−2 w0∇η/η, [Δ+(2∇f−b)·∇]F≤0. With |∇η|≤2, |Δη|=2N, inserting above Hessian inequality and multiplying by η² yields
 F²/(2N) ≤ (2M1+4N+24+4M0) F+2M2√F+8F^{3/2}.
For √F≥1, solve quadratic √F≤16N+√[2N(2M1+4N+24+4M0+2M2)]. If threshold fails, √F≤max(4M0,2√C0). At X0 η=1. This is elementary true score local Bernstein, no compact density lower ratio.

Actual b=−KX−rX−u/6 Pφ³±gP|∇φ|²±H e0, N≤5R³, Kmax=9R², physical bound |r|≤.17R², |H|≤.15 R^{2.5}, u=R/3,g²=3/(2500R). Tloc=1+||X0||. Fourier Cauchy ||φ||∞≤√N ||X|| and ||∇φ||∞≤√(NKmax)||X||.
 M0≤ (Kmax+|r|)Tloc+(uN/6)Tloc³+g√N Kmax Tloc²+|H| ≤2R⁴ Tloc³;
 M1≤Kmax+|r|+(uN/2)Tloc²+2g√N Kmax Tloc≤3R⁴ Tloc²;
 C0≤ N(Kmax+|r|)+(uN/2)Tloc²≤47R⁵ Tloc² (actual active div=0);
 M2=u N Tloc≤2R⁴ Tloc.
Plug & conservative arithmetic R≥3:
 **|∇logρ_±(X)|≤40 R⁴ (1+||X||)³.**
This bound is intentionally broad but polynomial in R; valid actual true positive stationary solution, not passive Gaussian. Thus |∇d|=(a/2)|w_+−w_-|≤40R⁴(1+||X||)³ (also w_s convex score). β, v_±, Va,Vs polynomial similarly; needed fixed-R weighted integrability above.

## 3. Uniform radial weighted d and ∇d with no smallness exponent loss

Already sealed actual radial stationary marginal z=Z/R for each ± and mixture ρ_s:
 p_R(z)≤exp[−γ R³(z²−400)] for z≥20, γ=4757/720000. Use cutoff21 and |d|≤1:
 Eρ_s z d²≤21 Eρ_s d² + e^{-41γR³}/(42γR³)^2
(using excess (z−21) tail). No Hölder loss on d exponent even if d decreases by any algebraic power.

For z≥21, |∇d|²≤102400 R^11 z³ by score bound. Thus
 Eρ_s z|∇d|² ≤21||∇d||²+
 102400 R^11 e^{-41γR³} Σ_{j=0}^4 binom(4,j)21^{4−j} j!/(42γR³)^{j+1}.
Tail exponentially negligible vs all fixed R powers. More generally polynomial score/drift observable G allows E z^m|G|² ≤21^m E|G|²+exp-small polynomial prefactor. This prices normalized radial weighting without sacrificing smallness exponent.

Root exact parity Fisher balance complements this: from ∇d=aβ+d Vs−Va and true solenoidality, for nonnegative bounded f(d),
 E f(d)|∇d|² = E f(d)a [P_grad^{ρ_s}β]·∇d
(choose antiderivative of f(d)a for β solenoidal removal, and of f(d), d f(d) for Va/Vs). f_m=min(m,a^-2); Cauchy and monotone convergence justify
 E |∇atanh d|²≤||P_grad^{ρ_s}β||².
a^-1/Fisher mixture & f=1 likewise. This establishes actual parity gradient control; does not show it is small at RG scales.

## 4. Actual mixed Hodge reference row: where the radial bound pays and where it does not

B_ref explicit antisymmetric linear form from existing Gaussian algebra but evaluated under true even ρ_s. It has fixed p row norm²≤4g² Z (complex mode); for real camera row after translation-invariant weighted expectation same factor holds, because B equivariant and weights d²,|∇d|² spatial-translation invariant. Define q=β−δρ_s B_ref. Positive δ product rule:
 Vs=P_sol^{ρ_s}(dβ)=δρ_s(d B_ref)+P_sol^{ρ_s}(d q−B_ref∇d).
For any fixed unit real linear f, exact H^-1 of true divergence-free **reference mixed** source:
 ||A_{ρ_s}^{-1/2}[δρ_s(dB_ref)·∇f]||² ≤E d²||B_ref^T∇f||²≤4g² R[21||d||²+exp-small].
This is uniform in R (4g²R=12/2500), no smallness exponent loss and no uniform Poincaré. For the direct row of residual B_ref∇d,
 E |(B_ref∇d)·∇f|² ≤4g² R[21||∇d||²+exp-small].
This is **unprojected** row bound, not P_sol(B_ref∇d) after full-state gradient removal (which mixes modes). A global op bound via ||B_ref||≤2g√(NZ) loses R³ after square; do not use it as uniform row. q similarly can be written using explicit Gaussian χ and passive normal residual plus B_ref∇h_s; score polynomial and radial tail allow weighted radial truncation no loss in d but no small R prefactor or actual low projection bound. These direct residual prices do not close full Vs. Exact weighted test identity in §1 is a better signed route: removes q and B_ref∇d algebraically entirely, replacing by d times true odd current and weighted camera test projection.

No new physical trajectory, no original acceptance change. Gate D unchanged.
