# 真被动 full Q 的 finite-h central thermal cross，以及 arbitrary retained-low 的弱壳预算

Independent audit of tirg_full_q_slow_shell_thermal/REPORT_ZH.md. 原 physical normalized ψ=X/√R, V=R³, g_R√R bounded, engineering D_X=1, fixed h=.004. Actual passive Gibbs conditional proof; no real physical experiment, no actual active model replacement.

## 1. Audit instant slow-low full-Q source

Root proof correct. For mathematical reduced joint model with fixed finite slow low set and safe outer H, low test derivatives supported bounded slow x (or small planar x), ∇_H F_i^phys=ũP_H(e_i x y)+(ũ/2)P_H(e_i y²) (pure low e_i x² excluded). True nonzero-background conditional moment Eν Z_H=O(n), EνQ4(y)=O(n²), hence V Varν(F_v)≤C||v||² n; small x amplitude √n ⇒ n². Engineering QL_eng q=−R^(5/2) Q F_{∇_X q}^phys, so ||Bq||²≤C R^5 n/V=CR²n (or R²n²). Full passive Q gap η≥cR² from conditional BL for all x, even though low derivatives supported bounded class; w=S^-1 Bq need not remain supported there. Thus ||S^1/2 w||≤C√n (or n). Actual conditional E_i^eng=R E_i^phys, centered variance O(n/R), derivative mean O(√R n) broad or O(√R n^1.5) small planar. Full-Q low feedback estimate n/R+n^1.5 broad and n^1.5/R+n^2.5 small correct, with g_R√R fixed. Anti-curl instantaneous sign as previous.

## 2. Exact central finite-h high cross memory, explicit slow path assumption

Let P=conditional low projection, Q=I−P, S=−Q L_eng Q on actual passive high-centered Hilbert, B=QL_eng P. Form decomposition S=S_H+S_L^Q; η=cR². Let q_f(s),q_g(s) be **supplied** differentiable low-only families on s∈[0,h], with engineering first two spatial derivatives uniformly bounded, supported same bounded slow low x class as §1. Also assume ∇_X \dot q_f,∇_X \dot q_g uniformly bounded supported the same class (or keep their explicit bound M_t). Values can be unbounded outside support only if form integrals exist; all used products derivative-supported. This assumption is not verified for actual reached q=P_s(df). Define
 U_f(s)=Σ_i E_i^HH ∂_{X_i} q_f(s), V_f(s)=Q U_f(s), C_f(s)=S_H V_f(s) in forms.
For each b, a∈[0,h−b], s=h−a−b, actual central leading HL cross response
 I_fg = g_R ∫_{b=0}^h ∫_{a=0}^{h−b}〈C_f(s),e^{-aS}B q_g(b)〉 da db.
This is one genuine full-Q central propagator block in reduced passive proof model, not total movie or raw actual R*. Since S_H=S−S_L^Q, strong form integration in a (smooth core, then by spectral/energy bounds):
 I_fg/g_R =
 ∫₀^h 〈V_f(h−b),B q_g(b)〉 db
 −∫₀^h 〈V_f(0),e^{−(h−b)S}B q_g(b)〉 db
 −∫triangle 〈\dot V_f(h−a−b), e^{-aS}B q_g(b)〉 da db
 −∫triangle E∇_L V_f(h−a−b)·∇_L[e^{-aS}B q_g(b)] da db.
Signs: derivative d/da of V(s) product =−dot V(s)·...−V(s)· S e^{-aS}..., integrate. Last term true low derivative feedback, not simply clamped semigroup.

The first anti I_fg−I_gf matched b→h−b equals actual instantaneous thermal covariance curl anti of root; bounds h times broad O(n^1.5√logR+nδ+L/R) or small planar O(n^2.5+√n/R).
For boundary/retardation, from true conditional variance and support ||V_f||≤C√(n/R), ||dot V_f||≤C M_t√(n/R). ||Bq_g||≤C R√n (or R n small). Use ||e^{-aS}||≤e^-ηa, g_R≤C R^-1/2, obtain respectively
 boundary O(n/R²), retardation O(h M_t n/R²) broad,
 or O(n^1.5/R²), O(h M_t n^1.5/R²) small.
No spectral gap for low modes needed; only actual passive conditional high gap. Centered endpoint not automatically zero because w_g actual reaches x outside support; Cauchy pays it.

For low feedback term use true full gap smoothing ||S^1/2 e^{-aS}||≤C a^-1/2 e^-ηa/2, integrate a to ∞ ≤Cη^-1/2. ∇_L V_f decomposes exactly centered E times Hess q_f minus ∇q_f times ∇W; same bound as instant slow model. Thus total h-weighted feedback O(h(n/R+n^1.5)) broad or O(h(n^1.5/R+n^2.5)) small.
Combining gives actual finite-h CENTRAL leading anti thermal block:
 broad O(h[n^1.5√logR+nδ+L/R+n/R]+(1+h M_t)n/R²),
 small O(h[n^2.5+√n/R+n^1.5/R]+(1+h M_t)n^1.5/R²).
For constant q_f,q_g, M_t=0 and direct truncated integral follows same formula. For genuine varying q, explicit bound requires time derivative ∇dot q, not just q values. No control of outside-Q propagator feedback, actual active conditionals, B primitive correction terms, Va score residual, or physical p/J normalization.

## 3. Arbitrary actual passive retained low x, safe shell-summed weak aggregate

Now drop slow background assumption, retain **actual full passive joint Gibbs** on original retained sphere. Partition safe high region into disjoint shells H_j. Each shell own P_j=E[·|all rest], Q_j, S_j=−Q_j L_eng Q_j, B_j=Q_j L_eng P_j. Conditional high Hess≥c independent arbitrary rest (quartic Hess positive). For same fixed camera-only bounded low q (camera lies outside all H_j) with bounded engineering gradient, define v(X)=∇_X q in fixed camera directions, hence same physical reconstructed bounded spatial field e_v for every shell. No pure low x³ assumption needed for conditional derivative:
 ∇_{H_j} F_v^phys=(ũ/2)P_Hj(e_v ψ²).
Conditional BL ⇒
 A_j=R^-2||B_j q||²≤C E||P_Hj(e_v ψ²)||².
Same v across j, pointwise orthogonal sum ≤||e_v ψ²||², so Σ_j A_j≤C E Q4≤C. Full passive S_j gap c R² gives Σ_j ||S_j^1/2 S_j^-1 B_j q||²≤C. Does not bound each shell source by mode density n_j.

For fixed finite camera thermal E_i^j=(1/2)∫ e_i ψ_Hj², physical,
 Z_j^i=V E Var(E_i^j|rest_j)≤C E||ψ_Hj||²,
 Σ_j Z_j^i≤C E Z. Then for supplied same camera time-family q(s) with bounded ∇q_f/Hess/∇dot q_f (not necessarily true propagated all-low), centered U_f^eng norms ≤C√(Z_j/R), source ≤R√A_j. Cauchy across j shows shell-summed finite-h endpoints/retardation O(R^-2) and centered Hess-q_f portion low feedback O(R^-1), provided uniform bounds for q time family; if q(s) changes, use dominating A_j^* with bounded camera directions: A_j^*≤C Σ_camera E||P_Hj(e_i ψ²)||², also sums O1. No slow x condition. This is genuine safe weak aggregate for arbitrary actual passive low backgrounds, not total anti-curl.

## 4. All-low mean derivative: exact weak spatial L1 budget and missing complementary estimate

Key caveat: ∇_L W_i^j includes **all retained low directions**, not only finite camera derivatives. For each fixed low test e_k, conditional Cauchy of V Cov yields shell sum E|∂_k W_i^j|²≤C (E Z² E Q4²)^1/2. Cannot sum over k all low without mode loss (nor treat w_g gradient as camera-only). Instead obtain exact weak spatial all-low representation.

For physical E_i^j, actual conditional w_i=∇_{H_j}(−L_phys,H_j)^−1 E_i^j, Witten eq D1 w_i=M_i ψ_Hj. Hess of actual U on H_j contains A_H≥c and ũ/2 P_H M_{ψ²}P_H. Take inner product with w_i to get
 Eν||w_i||²+Eν||ψ w_i||² ≤C Eν Z_Hj
(ũ lower bound original 1/3). Exact conditional derivative for arbitrary low v:
 ∂_v W_i^j =−V Cov(E_i^j,F_v)=−(ũ/2) Eν∫ e_v ψ² w_i.
Thus reconstructed all-low gradient is P_low applied to unprojected f_i^j(s)=−(ũ/2) Eν[ψ(s)^2 w_i(s)]. Unprojected spatial L1 obeys
 ||f_i^j||₁²≤C E[Z|rest_j] E[Z_Hj|rest_j].
Because Z=Z_rest_j+Z_Hj, Jensen gives Σ_j E E[Z|rest_j] E[Z_Hj|rest_j] ≤Σ E[Z Z_Hj] ≤E Z². Therefore **Σ_j E ||f_i^j||₁²≤C**. This does not imply same for sharp P_low L1 (not bounded), but is exact dual bound when tested with low spatial sup norm. For a dyadic low receiver cutoff L, smooth Fourier projection L1→L² bound ≤C L^{3/2}, so summed squared projected gradient ≤C L³. Actual all-low w_g Dirichlet controls only spatial L², not complementary sup/weighted high frequency suppression. Thermal mean derivative feedback thus remains unpaid except bounded slow support (§1) or independent projected derivative estimates. Actual low gradient could have high spatial concentration; translation invariance alone not enough. New necessary estimate can be phrased on actual joint pairing with f_i^j rather than global L∞ of arbitrary gradients.

A second obstruction to per-shell smallness: Σ A_j=O1, Σ Z_j=O1 only imply most equal-density shells small (Markov), but exceptional shell may carry order-one source and energy. No uniform per-shell n_j or total Jp suppression follows without actual diffuse conditional spectral energy or signed cancellations. Any field with concentrated Fourier shell is compatible with moment/translation bounds alone; not claimed actual invariant.

All above actual passive source/propagation mathematics; actual active ρ_s needs high-gap/source and independent physical p/J. Original Gate D NOT PASS. Zero physical integrations.
