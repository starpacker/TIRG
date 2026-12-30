# 夜间并行轮 36：真实 clamped 高场可在一个快照以 V^−1 精度解码软参数；高信息与时间箭头快消失可同时存在

**Gate D OPEN。** 原 3D fixed-drive/zero-field full model 未改，原相机与 .004 冻结协议不变；0 新物理积分。此次在原真实 interacting active high component 的 mathematical prescribed-low reference 中证明一个**正能力结果**，而非再写未知上界：固定软 single-mode amplitude 能由高场快照以 microscopic precision 解码，Fisher ∼V；同一 reference 的快混合又使固定慢 cadence 的箭头指数消失。它说明 actual high-state encoding saturation 并不反常；第一关不能以“高模本身快”直接推出低临界标签不可被高场学习。仍严格区分原 endogenous low model 与 prescribed complement comparator。

## 1. 真实高参考模型、几何与参数选择

取原 Fourier cutoff 内 H={.35≤|p/R|≤.75}（或一直到1；本 proof 用 interior overlap）。其余 retained coordinates 数学上冻结到 ell=m+δ e，其中 m 是固定 bounded homogeneous background，e=norm1 real retained low Fourier（constant e=1 或一个 real cos/sin mode, physical κ_e=|k/R| sufficiently small fixed cutoff κ_*, 不与 H 重合），δ∈[−δ0,δ0]。ν_ell 为真 interacting active clamped stationary law dy=P_H b(ell+y)dt+sqrt(2/V)dW_H，原 a=.18sqrt3, τ≥−.234（同原 σ、sharp P）。此处 H 可用于 prior soft-curl high annulus 的子集；其他冻零模式不是实际 original full conditional history。真实 common high metric contraction κ_H≥.579576645, Poincare C_H/V, C_H<2.271 (ROUND26) 对这样的 H 子集成立。所有比较仍仅解析，不是新 physical run。

### A. homogeneous reference 中纯 high quadratic field 的 interior mass 有真实严格下界

需要
  Eν_m ||P_Q X²||₂² ≥ c0>0, X=m+y,
某 fixed interior physical shell subset Q⊂H（与 H boundaries 正距离，symmetric ±）。几何用 p0=(.45,0,0), q0=(0,.45,0), k0=p0+q0=(.45,.45,0)；取 k in small ball radius .02 near ±k0、p in radius .02 near ±p0，p,k−p∈H（radii around .45），k interior radius .636. 定义 normalized real packet e_x，其在所有 H Fourier coefficients 等幅 N_H^−1/2，平移 phase x。则 packet squared coeff c_k=count(p,k−p∈H)/N_H. For k∈Q, c_k≥c>0 uniformly large R by interior lattice cube count, #Q≥cV, max |c|≤1。因此 A_R²=||P_Q e_x²||²≥c V. A_R 与 x 无关。

真实 high reference state directional score along e_x（不同于 parameter score）可用 ROUND31 terminal shift:
  Eν_m s_{e_x}²/V≤ C E∫_0^1 ||θ'e_x−θ Db_H(X_t)e_x||² dt≤C .
此处 packet sup grows sqrt V，不误用 normalized Fourier pointwise bound；实际 homogeneous law translation invariance 给
  E||X² e_x||²= E∫X⁴·||e_x||²=E Q≤C,
  E||DX·De_x||²≤E G·||De_x||²≤C,
linear norm≤C because band. 所以 uniform Fisher actual reference。

令 F=P_Q X²，ψ_x=P_Q e_x²/A_R。Condition on all high coords except scalar t=<y,e_x>；<F,ψ_x> is exact quadratic t, leading coeff A_R, անկախ其他系数和 m。1D conditional Fisher J, conditional density sup≤sqrt J/2；quadratic sublevel length≤2sqrt(2u/A_R) ⇒ E[<F,ψ_x>²|rest]≥A_R²/(20 J²). Average Jensen over true conditional gives ≥A_R²/(20 C² V²). Translate x average then Parseval:
  E||F||² ≥ A_R^4/(20 C² V² max_{k∈Q}|c_k|²) ≥ c0 .
与 ROUND15 sharp-projection loss proof 一样 exact geometry + Fisher，不用 Gaussian Wick moments。

For e constant, w_e=P_H(e X²)/6 directly has E||w||²≥c0/36. For normalized real soft cos/sin e, translation symmetry of homogeneous ν_m gives diagonal Fourier covariance: |(e X²)_p|² expectation half sum of two shifts (cross zero for nonzero k). For κ_e sufficiently small, all p∈Q ± e charge shifts still H; thus E||P_H e X²||²≥c0 (same crossterm algebra, no pointwise independence). This is uniform over soft direction and bounded m. Active parameter response term is
  ∂_e b_H =−w_e + 2a P_H DX·De,
  ||2a P_H DX·De||_{L²(ν;L²)}≤C κ_e .
Consequently for κ_e<κ_* small enough, the actual homogeneous reference signed response
  N_e(0):=−Eν_m <∂_e b_H,w_e> ≥c1>0.
This is strict positive uniform identification coefficient with active term included; no need assume active skew response zero.

## 1. soft single-wave clamped reference 的 local mean bound 与真正 uniform nonlinear statistic variance

ROUND24 high homogeneous y had global CM Lipschitz op≤C/sqrt V yielding local all p. Nonhomogeneous deterministic ell general cannot simply assume mean field sup. 此处 single low Fourier perturbed reference 可严格补上：

Let e_θ(x)=sqrt2 cos(k·x+θ) (sin analogous), ell_θ=m+δ e_θ. Stationary high means ̄y_θ translation-equivariant. Spatial translations in the kernel of character k leave prescribed ell fixed, so ̄y depends on x only through one phase k·x; Fourier support of its mean is integer multiples n k (even nonprimitive k, torus character kernel). Different θ correspond a translation of mean profile. Same-noise high contraction relative homogeneous reference (y_m mean zero) yields ||̄y||₂≤C|δ|. Parameter tangent in phase θ has source P_H Db(δ ∂θ e_θ), normalized bounded direction with sup and D uniformly bounded; high contraction + ROUND28 clamped aggregate Q moments gives (E||∂θ y||²)^.5≤C|δ| (pullback). Therefore ||∂θ ̄y||₂≤C|δ|. In one-dimensional phase coordinate H¹→L∞:
  **||̄y||∞≤C |δ|**.
This avoids high-dimensional sharp ball Lp projector (ones of earlier hard gaps). Physical derivative of mean D̄y also uniformly bounded by band smooth multiplier (or 1D Bernstein with nκ_e≤1). For e constant, reference homogeneous, mean y zero anyway. For δ small fixed, m bounded, true X local means bounded.

True high Gaussian-input Lipschitz op C/sqrt V, point evaluation & physical D evaluation norms O(sqrt V), so centered local y and Dy all fixed moments uniform by Gaussian concentration. Together actual deterministic mean bound gives **sup_x Eν_ell |X(x)|^p+|DX(x)|^p≤C_p** for this bounded single-wave class. This is specifically clamped single-phase, not actual full low field or arbitrary extensive multi-wave background.

We also need projected polynomial fields, because statistic below involves actual b_H P_H and w_e. For any such field P_H g(X,DX,e) low-degree polynomial used here, noise derivative factors M_{local polynomial} times Y=ᶜ y or D Y, op≤C/sqrt V (Y range in H). Schatten multiplication
  ||M_f P_H||_{S_p}≤N_H^(1/p)||f||_p
and Gaussian spatial Lp Poincare (ROUND24) give centered projected field all fixed spatial-probability Lp moments uniform. For its deterministic mean, shift e together with ell in θ; product mean is again one-phase. Its θ derivative in L² bounded using ∂θ y L² and local moments:
  ||∂θ E X^j||₂ ≤ C_p (E||∂θ X||₂²)^.5 (bounded fixed local moments via pointwise Cauchy),
same derivative DX since band D op≤1; deterministic e_θ and derivatives bounded. P_H L² contraction preserves H¹ in phase. Mean L∞ uniform by 1D Sobolev. Therefore projected X²e, X³, |DX|², and b_H (also linear terms) retain uniform spatial-probability moments required below, without pretending original sharp P Lp bound. In homogeneous case simpler expectation high components vanish unless phase from low e, also removed by high projection.

Let X_0=m+y, **fixed statistic**
  F_e(y)=∫ e X_0³/18,
  T_e(y)=L_H^{ell=m} F_e(y),
w_e=∇_y F_e=P_H(e X_0²)/6. T_e explicitly computed on high snapshot y using original clamped reference drift at δ=0; it is not a trajectory measurement. Δ_H F_e=(N_H/3)∫ e X_0 is constant in y because e∈low; derivative zero. Thus
  ∇_y T_e=Db_H(m+y)^* w_e + (D²F_e)b_H(m+y),
  D²F_e=P_H M_{e X_0} P_H/3 .
The two terms have uniformly bounded mean squared high spatial norm under ν_{m+δe}: Db^* w = linear + X_0²w + D·(w DX_0), projected D L² op≤1; products bounded via preceding actual local moments of X,w,DX,b. Therefore true high reference Poincare gives
  **Var_{ν_{m+δe}} T_e ≤ C/V** for |δ|≤δ0.
This is uniform across soft k and R, and leaves intact actual non-Gaussianity.

## 1/3. 真 reference soft parameter Fisher Θ(V) and one-snapshot decoder of microscopic accuracy

Original projected high drift with ell=m+δe:
  b_δ=b_0+δ B1(y)+δ² B2(y)+δ³ B3,
  B1=−P_H e X_0²/6+2a P_H DX_0·De,
  B2=−P_H e² X_0/6+a P_H|De|²,
  B3=−P_H e³/18.
All linear K,τ terms in e vanish projected H. Stationary actual ν_δ:
  μ_T(δ)=Eνδ T_e
        =−δ Eνδ<B1,w_e>−δ² Eνδ<B2,w_e>−δ³ Eνδ<B3,w_e>.
At δ=0, μ_T(0)=0 and μ_T'(0)=N_e(0)≥c1 from §1. Need uniform derivative near 0, not finite-R analytic radius assumption: true stationary tangent v_δ=∂δ y has uniform probability L² norm moments by high contraction and ||∂δ b||≤C(1+sqrt Q). Derivatives of expectations E<B_j,w_e> controlled directly:
  E[<D_y B_j v_δ,w_e>+<B_j,D_y w_e v_δ>].
Move X factors to w/B_j in L² products, active D v_δ has L² op≤1, bounded e,De, use uniform projected local moments and v_δ L²; yields |derivative|≤C, no spatial Lp of v_δ needed. All remainder coefficients bounded similarly. Finite R parameter derivative follows pullback + localization (same reference stationary tangent argument ROUND31). Thus choose δ0>0 small **independent of R, e** (κ_e≤κ_*) such that
  **c1/2 ≤ μ_T'(δ) ≤ C** for |δ|≤δ0.
This is actual monotone calibration, not simply nonzero infinitesimal parameter Fisher.

Consequently scalar estimator \hat δ=μ_T^-1(clip_{μ_T interval} T_e(y)) has true **uniform conditional MSE Eνδ |hatδ−δ|²≤C/V** for any δ in interval. One high state snapshot suffices; decoder existence uses exact stationary reference mean function, no claim it is an original accessible sensor. If T_e is further read with independent Gaussian error variance c/V, same MSE bound; just an analytical benchmark channel.

For reference parameter score s_δ, mean derivative μ_T'=E s_δ (T_e−mean), so
  I_δ=E s_δ²≥ (c1/2)²/Var T_e≥cV,
and ROUND27 analogous fixed ell param upper via true Poincare and directional source yields I_δ≤C V. Hence **true static high reference soft-parameter Fisher Θ(V)** at *fixed finite active drive*, even in 3D. At homogeneous m reference δ=0, Fisher under all such soft Fourier directions transforms by original translation, distinct charges orthogonal in Fisher matrix, real sin/cos scalar blocks. Thus for growing block of soft modes with κ≤κ_* (local param perturbations, not simultaneous extensive changes), reference local Fisher matrix ≽c V Id, rank full. We did not assume high state independent modes.

If δ random prior held fixed across high process, supported inside ±δ0, width S=Var δ→0 with actual normalized entropy lower h(δ)≥.5log S−C, then by estimator MSE,
  I(δ;Y_Hsnapshot) ≥ h(δ)−.5 log(2πe C/V) ≥ .5 log(V S)−C
(for high snapshot or noisy T_e readout, provided channel as above). If χ=VS→∞, this attains the **microscopic precision** information scale. This makes the earlier conditional-encoding branch of ROUND34/35 quantitatively plausible: a genuine interacting high field can statistically learn small slow background from static local response. “高模快，因此高模不知道软坐标” is demonstrably false even in exact clamped original drift family. This theorem is for true prescribed δ reference, not the actual endogenous ψ_e conditional distribution. Actual μ_ell versus ν_ell conditional concentration and feedback sign still unproved.

### Gate1 解释：为什么旧 high Poincare 不等于真实低反馈消失

Reference high conditional fluctuation of T_e is O(1/sqrtV); mean changes at O(δ) derivative. If δ itself true critical label width sqrtS=√χ/√V, slow conditional mean variation is sqrtχ larger than high fluctuation, so actual instantaneous high marginal can be slow via its dependence on low label despite every deterministic δ reference being fast. ROUND30 C_U is related to this genuine low-dependent conditional mean, not a term that can be bounded by uniform high Poincare variance alone. To prove original Gate1 one must determine the **actual effective restoring and generated conjugate field** after low backgrounds; this reference theorem does not guarantee actual low criticality, instead defeats a common shortcut in its exclusion. In particular it does not prove original q=0 fixed-field path is tuned, or that actual true r/ξ converge.

## 2/3. 同一真实 clamped high reference：静态 label 编码可强而 frozen long-cadence arrow 指数小

Take δ held fixed across each stationary high reference trajectory as above (drawn from any prior supported ±δ0). For each δ, actual clamped semigroup has uniform high Poincare/Dirichlet ⇒ true L² mixing δ_H(t)≤e^(−.76κ_H t) with rate>.44. At original physical lag h_R=.004R² used as a **mathematical comparison cadence**, consider single scalar nonlinear statistic T_e at five frames, with independent Gaussian noise variance c/V. This readout uses a function of all H state (not original low cameras A/B, not equal original observation budget), same frozen gap only for comparing physical times. It allows static δ reconstruction MSE C/V above even with noise. Normalized whitened latent √V T_e has all fixed moments growing at most polynomial V (uniform T_e moments from true projected local Q estimates); dimension fixed 5. ROUND20 actual L² mixing → finite Gaussian-convolved observation KL bound via quantization/coupling uses ordinary p moments; polynomial factors here cannot overcome e^(-cR²). Explicit simple derivation: for fixed 5-dimensional latent vectors with moments O(V^{p/2}), truncate cube M_R polynomial large, mesh ε_mesh chosen exponentially small R², rectangular mixing via δ_H bound → TV to independent marginals exponentially small (choose mesh exponent small enough); tails need exp threshold rather than polynomial, choose M=e^(c'R²), moment bound yields tail e^-cR² times poly V; W2 interpolation with true higher moments then Gaussian transport:
  D(P_δ^movie||Q_δ^movie) ≤ C R^C exp(−cR²).
Same argument for any fixed finite set of true high-mode Gaussian readouts with at most polynomial raw scaling; no normalized exponential assumption. This is actual high reference, not Gaussian OU; high EPR positive at fixed drive (prior curl), conditional fixed δ mixing uniform. Mixture over δ prior held fixed throughout movie has equal forward/reverse weights, KL convexity
  I_mix≤Eδ I_δ≤C R^C exp(−cR²).
Although latent mixture process carries persistent δ label information, independent product conditional on δ is reversal invariant; the mixture's time-direction signal still only comes from tiny conditional correlations. Thus **same high readout may encode a growing static label at MI≥.5logχ−C but have exponentially negligible time-direction KL at slow cadence**. In actual original model δ is not held fixed; its dynamics/conditional feedback may create arrows. This is a well-specified true interacting comparator that separates label information from time-direction irreversibility, not an added hidden motor claim and **not an original Gate D PASS**. Formal original A/B compare measured nonzero low charges and fixed readout; must still prove actual same-critical-family IA<IB, Jp vs pair-power/J², and independent clocks. No proposal to change sensor or physical dynamics.

**总结**：第一次给出原 clamped high reference 对单软参数的 uniform monotone calibration/Fisher Θ(V)/microscopic decoder，同时证明该 reference 的真高动态 fast arrow suppression；这为 actual hidden encoding branch 提供真实机制，给 first gate 的有效源/恢复力下一项明确约束。原 full endogenous low/high critical family still unproved，三关仍 OPEN。