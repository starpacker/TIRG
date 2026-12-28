# 真 even 一帧 mixed radial 矩：全实际奇偶参考的高压缩有号消元与余项

Pure mathematics, original stationary parity pair and actual asymmetry λ/orientation θ homotopy (no physical retuning), fixed noisy even b,c h=.004. Uses actual μ=ρ_s true sign mixture, **not passive Gibbs**. No physical integrations, no calibration/confirmation transfer. Target one-frame predictive mixed moment and high direction; does not claim actual critical pJ or final Gate D.

## 1. Direct actual conditional radial moment and stationary normalization cancellation

At first even power observation y0, f(X)=g(y0|S_b,S_c) bounded detector likelihood (peak finite for fixed noise); π0^λ^- stationary ρ_s(1+λd), first even frame density ℓ0=〈f〉_μ independent λ,θ by parity. Take g(X)=S_i or another real radial polynomial/truncated bounded test. True one-frame predictor
    ℓ0 π_1^-(g)=〈f,P_h^{λθ}g〉_{ρλ}.
Thus actual mixed radial moment at corner λ=θ=0 is derivative of this two-time pairing, exactly same as reachable transport formula E[Wλθ g+...]. In particular for g=S_i, derivative E[Wλθ S_i+B_i] with B_i=Wλ Aθ_i+Wθ Aλ_i+Aλθ,i. At first one-frame Wλ=d(initial) (conditioned first frame), θ and mixed initial weights0; derivative of raw radial first moment uses B_i, while bar AA enters quadratic radial moments (S_b S_c or S_i²) at next Laguerre degree; not silently zero Hess power contribution. At any fixed λ and θ=0, P^{λ0} reversible in actual ρλ, ∂θ antisymmetric. Differentiate orientation once:
    ∂θ〈f,P_h^{λθ}g〉_{ρλ}|θ=0
       =∫₀ʰ 〈P_{h−t}^{λ0} f,(λ V_s+V_a)·∇ P_t^{λ0}g〉_μ.
Because ρλ vλ=μ(λVs+Va), true normalization denominator cancels exactly. Now ∂λ at0 gives directly
    ℓ0 π^-_{1,λθ}g
      =∫₀ʰ 〈P_{h−t}f,Vs·∇P_t g〉_μ dt
        +∫₀ʰ [〈D_{h−t} f,Va·∇P_t g〉+〈P_{h−t}f,Va·∇D_t g〉] dt,
    D_t=∫₀ᵗ P_{t-s} (D∇d·∇) P_s ds, P_t=e^{t L_s}, L_s=Dμ^-1 div(μ∇).
All actual parity density correction d in stationary derivative and direct current correction −dVa cancel globally into Vs and one gradient d insertion. This is exact mixed sign/current cancellation, not a proof source magnitudes small (Vs and D_t remain). It is half signed antisymmetric two-time pairing at reversible corner, since derivative θ skew for all λ. Not fixed-drive total λ,θ integral yet; genuine per-frame predicted radial moment at corner (or θ=0 with actual λ derivative analog). No assumption passive field high gap.

## 2. Equivalent half-density derivation: exact high compressed integration by parts

Conjugate generators to actual fixed μ Hilbert by multiplication √(1+λd), at λ=θ=0. True operator derivatives
    B=−½(L_s d) multiplication, T=Va·∇ skew,
    J=(Vs−dVa)·∇−½ Va·∇d skew,
endpoint derivative of f,g is df/2,dg/2. Here B not pure Gaussian source; T actual current. Direct J antisymmetric source integral =∫〈Vs−dVa, f_L∇g_b−g_b∇f_L〉 with f_L=P_{h−b} f,g_b=P_b g. Let P (operator) actual μ conditional projection on low coordinates, Q=1−P. H_Q=−Q L_s Q closed conditional form compression; S_Q(a)=e^−aH_Q. No assumed gap. In full double Duhamel mixed B/T, isolate central Q-only compression piece (remainder actual P/Q feedback retained):
    2∫_{a,b≥0,a+b≤h} [〈B_fL,S_Q(a) T_gb〉−〈T_fL,S_Q(a) B_gb〉] da db,
B_f=Q Bf,T_f=Q Tf, f_L=P_{h−a−b}f,g_b=P_b g. Symmetric B/T swap yields factor2 after anti-sym f,g; this central piece is not the whole double integral. Exact product derivative
    B_f=½H_Q Q(df)+½ Q[dL_s f+2D∇d·∇f−L_s P(df)].
Proof L_s(df)=d L_s f+f L_s d+2D∇d·∇f, decompose Q and P. All form/domain operations on compatible smooth cutoff; where Q(d f) in form domain use this pairing, no singular inverse needed.

Integrate H_Q term in a: first fixing b so left time derivative −L_s f_L, second fixing s=h−a−b so right time derivative −L_s g_b. The derivatives of fL/g_b **exactly cancel d L_s f and d L_s g from R above**. Define residual
    R_f^*=Q[2D∇d·∇f−L_s P(df)].
Then this central Q double contribution equals exactly:

(instantaneous)
    +∫₀ʰ [〈Q(d f_{h−b}),Q T g_b〉−〈Q T f_{h−b},Q(d g_b)〉] db
(far boundaries)
    −∫₀ʰ〈Q(df),S_Q(h−b) Q T g_b〉db
    +∫₀ʰ〈Q T f_s,S_Q(h−s) Q(dg)〉ds
(residual kernels)
    +∫_{triangle}[〈R^*_{f_L},S_Q(a) T_{g_b}〉−〈T_{f_L},S_Q(a) R^*_{g_b}〉] da db.

Check instantaneous equals full 〈d Va,f_L∇g_b−g_b∇f_L〉 minus P-only pairings (replace both Q with P in displayed difference). Hence it **cancels high part of direct J dVa term** exactly, leaving Vs direct and low-projected dVa difference. Far boundaries cancel exact central-Q-only pieces of half-density endpoint contributions
    〈df,E_h(T)g〉+〈f,E_h(T)dg〉,
where E_h(T)=∫P_{h−b}T P_b db, skew. Indeed first endpoint Q-only =+∫〈S_Q(h−b) Q(df),Q T g_b〉; second from T skew Q-only =−∫〈Q T f_s,S_Q(h−s)Q(dg)〉. Correct signs. Any remaining endpoint depends on full P_t−S_Q(t)Q and low projection; retain all. In particular full central propagator P_a≠ S_Q(a)Q, so original double contribution decomposes by subtracting this piece and keeping actual remainder. QP_tQ identity via Duhamel involves QL_sP feedback, not free. This precise cancellation does not require η or stationarity of a clamped high dynamics, no high-mode Girsanov.

Residual R^* contains true conditional derivative of P(df) and full L_s of that low field; even if both inputs f,g camera-only, intermediate f_L,g_b are actual full propagated fields. Relative high source price now target R^* and T, and true feedback, low dVa and Vs. If actual μ=ρ_s conditional high form gap η_R~R² and relative dual norms paid, same first-moment retardation estimate (∫ a|kernel|≤η_R^-1 dual product) would control delay, but **even residual zero-order integral can remain O(1)**. No high-gap-only pJ inference. This exact elimination is consistent with earlier direct global mixed formula, not competing with it.

## 3. Audit actual full PASSIVE Q radial memory and physical scale (not transfer)

Root `tirg_full_passive_q_radial_memory/REPORT_ZH.md` checked independently: normalized physical ψ=X/√R, V=R³,ũ=u_R/R=1/3,r̃=r_R/R², K′=K/R² retains9. Original physical κ=R/3 implies these fixed numerical constants; engineering L_eng=R² L_phys, h=.004 fixed engineering. Safe high actual passive conditional Hess≥c gives conditional BL ⇒ full Q closed form (including retained low derivatives) gap ≥cR². This is true full passive Q compression, not clamped path. Actual quartic radial Gibbs IBP yields EQ4=O(1) for fixed normalized r̃,ũ; Q L_phys f for finite camera low tests is high covariance of actual physical U_i, BL yields V||Q L_phys f||²≤ũ² d0/(2c) E ||∇ψ f||² Q4. D0 finite real modes and ∥e_i∥∞≤√2; quadratic high derivative cross zero exactly. For bounded engineering gradient C_f independent R, ∇ψ f=√R ∇X f, so ||Q L_eng f||²≤C R² C_f². Thus true passive Q retardation first moment O(R^-2) but zero moment O(1), exponential finite h tail; instantaneous selfadjoint correction even/reversible. All factors/sign/scales correct. Cannot transfer to actual μ_s automatically, unbounded radial powers need actual weighted gradient moments, physical noise scaling not assumed fixed C_f. Even passive mixed skew insertion Q A Q modifies inverse and endpoints. This is complementary: our actual algebra removes one leading high piece, but actual residual and full feedback still need conditional physical price.

## 4. Actual μ_s high conditional bounded gap obstruction / explicit sign-mean fee

At fixed rest X, actual mixture conditional μ_s,E = Σσ πσ(X)ρσ,E, π±=(1±bar d)/2, bar d=E_μ[d|X]. For any u, exact
    Var_μ(u|X)=Σπσ Var_ρσ,E(u|X) + π+π−(Eρ+u−Eρ−u)²,
second term =Cov_μ(d,u|X)²/(1−bar d²) ≤ r_d(X) Var_μ(u|X),
    r_d(X)=Var_μ(d|X)/(1−bar d²)≤1.
Thus if true conditional sign-gap r_d≤1−δ uniform (or suitable weighted directional average), absorb sign-mean contribution. It is NOT implied by separate within-arm Gibbs closeness. Each sign arm true clamped eigenshell gradient νσ,E with curvature η (R3 all rest exact SOS; critical generally not proved) and actual relative score −vσ,E/D gives previous bounded affinity-transfer
    E Var_arm(u|X)≤(1+ε)/η E||∇_E u||² +[4 Kcond +(1+1/ε) J_E/(η D²)]||u||∞².
Here Kcond mean true shell conditional KL, J_E actual shell velocity²; for actual μ mixture average both arm constants. For bounded actual μ_s reversible propagation u_t=P_t f use stationary energy ∫ E||∇u_t||²≤Var_μ f/(2D). If sign-gap δ and uniform conditional η hold then
    ∫₀ʰ ||Q P_t f||² ≤δ^-1[(1+ε)/(2Dη) Var_μ f
          + h(4Kcond+(1+1/ε)J_E/(ηD²))||f||∞²].
Actual high gradient term positive R^-2 if engineering η~R², but current/affinity and sign gap may defeat (J_E can grow, r_d can near1). This is for bounded reached tests, NOT unbounded full Q Poincare or radial moment; truncation/weighted tails additionally needed. Original R3 conditional KL evidence, true arbitrary-rest η, fixed actual sign density don't prove uniform δ or critical η. The precise missing physical signed source condition for mixed detector moments is actual R^*–T high kernel plus full P/Q feedback and low-projected dVa/Vs, not another detector representation. No new simulations or Gate D PASS.
