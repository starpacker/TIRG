# 原 b,c 固定 h=.004：真实 physical weak-gu static score 余项的全部低三模传播 placements 符号

Pure mathematical Gaussian tangent of original passive model (positive m reference), not new physical integration. Use exact physical quartic u derivative score residual from prior lattice ledger; evaluate its bilinear weak g² response with unperturbed true Gaussian projected current. This is **one component of full g²u movie derivative**, not all u-measure/propagator/current changes or actual u=1 finite-drive.

## 1. Audit physical pure J chart

Root tirg_pureJ_weakgu_chart_transfer correct: C=(1/2)∫X² KX, ∇C=P(X KX)+(1/2)K P X², equals Vλ exact. VJ=−β−∇C, so for any true passive μ, vJ=−vβ, sJ=−sβ−C up to constant. Nonconstant u derivative score changes sign. In bilinear static gradient × current term, both signs reverse, hence same numeric component for pure J. Local cubic static residual cannot automatically rebrand as physical p; static chart t interval solving two triads uses C ordered coefficient Ksum/6, t=−(r_long−r_short)/18 as root, correct but not actual renormalization. Pure J zero input not killed; nonzero triad component below independent of zero/special triads by exact OU charge support (static gradient source is one of specified nonzero triads; cross kernel only matching neutral triad). Do not call this all pure J².

## 2. Closed exact single-neutral-triad kernel

For b=(1,1),c=(1,2), hidden e is c−b (K=9) or b+c (K=117), conjugate choices as needed. Let q_i=K_i+m, S_i=1/q_i, Q=q_b+q_c+q_e, A_i=2q_i, Sprod=S_b S_c S_e. Physical Gaussian solenoidal quadratic vertex on this neutral triad has ordered coefficients v_i=\bar K−K_i, \bar K=Σ q_iK_i/Q, Σ q_i v_i=0. Choose gradient static score perturbation s_r=r Σ_ordered(neutral triad and conjugate) X triple; all three distinct, so s_r=6r T, T=Z+bar Z (Z neutral product). Gradient drift ordered coefficient 3r for all i, total source a_i=v_i+3r. Both pure gradient and pure solenoidal source alone give zero even power antisym at weak g², verified algebraically; cross extracted by linear coefficient in r.

Centered powers f_b=|X_b|²−S_b, f_c likewise. Wick product Gaussian rates. Exact source V f_i=2a_i T, and
 V T=4 Σ_{cyclic i} a_i (S_j+f_j)(S_k+f_k).
Stationary first response of T:
 m1=(4 Sprod/Q) Σ q_i a_i=12 r Sprod.
First response E[f_i T]=S_i m1 (normal triad score s_r, Gaussian Wick); stationary degree2 covariance response
 m2= m1(a_b S_c+a_c S_b)/(q_b+q_c).
Define E(A)=exp(−Ah), I1(A,B)=∫₀^h e^{-A(h-t)}e^{-Bt}dt=(E(A)−E(B))/(B−A), repeated rates continuous. I2(A,B,C) symmetric second divided difference = exact ordered two-insertion time simplex integral. For arrow F_bc=〈f_b,P_h f_c〉−〈f_c,P_h f_b〉, weak g² coefficient is sum of
 M0=m2[E(A_c)−E(A_b)] (stationary density second term),
 M1=2m1[a_c S_b I1(A_c,Q)−a_b S_c I1(A_b,Q)] (stationary first × one insertion),
 M2=8 I2(A_c,Q,A_b)[a_c(a_e S_c+a_c S_e)S_b²−a_b(a_e S_b+a_b S_e)S_c²] (two dynamical insertions).
All three time/initial placements in this source component kept. Extract linear in r:
 K_stat=12Sprod (v_b S_c+v_c S_b)/(q_b+q_c) [E(A_c)−E(A_b)],
 K_first=24Sprod[v_c S_b I1(A_c,Q)−v_b S_c I1(A_b,Q)],
 K_second=24 I2(A_c,Q,A_b)[S_b²((v_e+v_c)S_c+2v_cS_e)−S_c²((v_e+v_b)S_b+2v_bS_e)].
K_total times r is signed static score component. This is also actual mixed parity orientation formula at Gaussian base (root independently agrees). Charge support at this order proves current/score interaction only on same triad, so independent short and long add. For pure J v flips and residual score flips, product unchanged.

## 3. Directed exact arithmetic, frozen h and existing ledger

Script low_triad_kernel.py uses rational q and h=1/250, 79th/80th alternating Taylor enclosures exp(−x) with x<80, exact divided differences and interval arithmetic. Existing tirg_weak_gu_renormalized_lowscore/LEDGER.json exact rational r intervals, SHA in output. No physical draws. Pure v and pure gradient interval contain zero; mixed extraction checked against full coefficient. Independent generic Wick contraction script verify_wick_kernel.py verifies M0/M1/M2 separately for both triads at both reference masses (**12/12 exact interval overlap**); root independent derivation of same total agrees numerically.

Outward rounded directed bounds:
|m|K_short per r|K_long per r|static residual contribution both triads|
|---|---|---|---|
|2.974|−5.3889888575e−6|−5.2958375545e−7|[−5.524736e−6,−4.759420e−6]|
|2.9078145815721927|−5.4557715264e−6|−5.3349046675e−7|[−5.599329e−6,−4.826163e−6]|

Reference m=2.974 terms correspond original comparison, matched m separate independent static reference, not same physical protocol mixing. Long triad only retained R≥4; both-triad result fixed-charge R→∞ support. Each exact K interval strictly negative; r intervals strictly positive from protected lattice ledger.

The sharp outer nonanalytic score piece alone r_boundary=π Σ_i q_i |i|/(54 Q) has directed exact evaluation with rational π and directed sqrt. Contributions both triads:
 m=2.974 **[−6.698007e−7,−6.697985e−7]**,
 matched **[−6.778812e−7,−6.778790e−7]**.
Each triad same sign, so no cancellation between them or between all three time placements **within this static score/current component**. This is genuine finite h, not small-time extrapolation. Independent detector powers leave cross covariance unchanged apart from known gains/constants; not normalized KL.

## 4. Exact scope and other u derivatives

Full physical F_bc(g,u) at coefficient g²u also differentiates underlying passive μ_u, reversible P_t^u, and true current v(u)=β−∇s(u), plus corresponding stationary second response. This calculation holds unperturbed Gaussian μ0/P0/current fixed and inserts the already derived static score derivative component; it does not evaluate those other terms. At least one explicit connected g²u high-loop diagram with allowed charges documented in prior proof; hence charge selection alone cannot guarantee remaining terms local or absent. Even though divergent common cubic scalar removed by physical redundancy (given r/H path), the nonconstant residual gives a strictly nonzero finite-lag component here. A signed all-placements cancellation against other dynamic/measure/current u terms remains a separate physical theorem. Do not assert actual u=1 or critical p/J or Gate D.

No new physical integrations.
