# True nonconservative R3 mixed local mass–spin at fixed h: both uncompensated J and β strictly signed

Original true passive interacting R3 r=u=D=1,H=0,N123, h=.004. Active weak tangent either V_J=−2P(φKφ) or V_β=V_J+Vλ=−Pβ, β=9|∇φ|². Reverse signs for opposite parameter convention. **Uncompensated** pure direction (no additional field counterterm). Fixed-step physical local mass potential C_{−i}=½∫e_iφ² and spin X_i, i=b,c, starting true stationary ρ_g of same tangent, p_h(V)=∂g∂η〈X_i(h)〉. This is genuine weak nonconservative coefficient, not conservative step or full fixed-drive Jp. No new physical acquisitions.

## 1. Actual stationary mean leading response and Witten anchor

Previously verified actual Witten rank-one Schur gives M_J=〈s_J,X0〉<−51.27, M_β<−29.74 (true nonGaussian sign). For actual passive 1-form A1, ∇P_t X_i=e^{-a_i t} e_{−i}+w_t (a_i=K_i+1),
 w_t=−∫₀ᵗ e^{-(t-s)A1} b_i e^{-a_i s} ds, b_i=B e_{−i}, B=(1/2)P Mφ² P.
Actual ∥b_i∥≤3.186. Thus ∥w_t∥≤3.186 t, and if ∥A1^1/2 b_i∥ bounded, ∥∇w_t∥≤ t∥A1^1/2 b_i∥ (D=1,Hess U positive).
No Gaussian approximation: exact variation of constants and contraction of true matrix-valued Witten semigroup.

Exact mixed response p_h(V)=−∫₀ʰ [〈s_V∇C,∇P_t X_i〉+〈∇C,∇D_t^V X_i〉]dt,
 D_t^V X_i=∫₀ᵗ P_{t-s}(V·∇P_s X_i)ds.
Then stationary score anchor equals −M J_i(h), J_i=(1−e^-a_i h)/a_i≥h−a_i h²/2. Residual bound
 |E_1|≤(h²/2)3.186 ||s_V∇C||,
 and dynamic part via scalar Gibbs IBP / P contraction:
 |E_2|≤||LC|| [ (h²/2)||V_i||+∫₀ʰ(h-t)||V·w_t||dt ].
Thus only actual weighted score norm and vector field product needed. Earlier true ||LC||<54.42 for both charges.

## 2. Actual score weighted norm and Witten forcing cost

At R3 strong convexity Hess U≥I. Actual stationary score s centered, Dirichlet identity ∥∇s∥≤∥V∥, Poincare ∥s∥≤∥∇s∥. For arbitrary scalar/vector z actual radial IBP with weight |z|² and r=1:
 E |z|² Z+(u/6)E |z|² Q4≤N E|z|²+2 E |z| ||X|| ||∇z||.
Young cancels Z term ⇒ E|z|² Q4≤6[N E|z|²+E||∇z||²]. Thus for s,
 ||s∇C||²≤E s² Z≤sqrt(E s² E s² Q4)≤sqrt(6(N+1))||V||²,
 **||s∇C||≤[6(N+1)]^1/4 ||V||<5.23 ||V||.**
No product of unrelated global moments; actual weighted radial. Score growth polynomial and form-domain justify by cutoff.

Actual ∥A1^1/2 b_i∥²=E||∇b_i||²+E b_i·Hess U b_i.
First ≤N EZ (derivative P(e_i φ e_j), complete Fourier basis). Kinetic+mass part ≤82 EQ4/4. Quartic part ≤(1/8) N^{1/3} E∫φ⁶:
 P_R L³ norm ≤N^{1/6} by interpolation L2 contraction and L∞ norm ≤√N (projection kernel L1≤√N); b_i=(1/2)P(e_i φ²), Hölder ∫φ²|b_i|²≤||φ||₆²||b_i||₃². This finite R bound is explicit, NOT assuming uniform ball Lp. True one-dimensional φ(s) marginal strongly log-concave with curvature ≥1/zplus: whiten a=K+1 then use Prékopa on convex quartic times Gaussian. It is even by global sign, so scalar marginal score monotonic implies E φ^6≤5 zplus E φ⁴ by integration by parts (no Gaussian moment assignment). Thus
 **||A1^1/2 b_i||²≤N z_new+82 q4plus/4+(1/8)N^{1/3} 5 zplus q4plus <43²**
using actual prior bounds z_new<3.868247, q4plus<40.580443, N^{1/3}<5, zplus<4.167796. Hence ∥∇w_t∥≤43 t.

For actual trigonometric cutoff R3, classical Bernstein inequality ||∂_j φ||₄≤R||φ||₄ and ||∂_j²φ||₄≤R²||φ||₄ (applies on each coordinate circle) gives deterministic
 ||V_β||≤9 Σ_j||∂_jφ||₄²≤243 √Q4,
 ||V_J||≤2||φ||₄||Kφ||₄≤486 √Q4.
Call constants C_β=243,C_J=486. Weighted radial for vector w_t gives
 ||V·w_t||₂≤C_V√(E||w_t||² Q4)
 ≤ C_V t sqrt(6[N(3.186)²+43²]) <137 C_V t.
Thus actual original finite time dynamic error bounded by
 **|E_2|≤54.42[(h²/2)||V_i||+(h³/6)137 C_V].**
No assumption stationary score field small or reached gradient stays low.

## 3. Exact true R3 BL quadratic force bounds and sign result

True per-mode BL for quadratic Fourier coefficient as previous active-mean report. For V_J c(p,q)=−(K_p+K_q), V_β c(p,q)=9p·q. Nonzero mode means vanish by translation. Summing variances and adding exact mean bound yields ∥V_J∥<483, ∥V_β∥<155, and for actual b,c:
 ∥V_J,b∥,∥V_J,c∥<39; ∥V_β,b∥<15, ∥V_β,c∥<9.
Conservative exact rational witnesses in verify.py, originally no samples. Therefore
 p_h(V) ≥ M_abs_lower (h−a_i h²/2)
       −(h²/2)3.186*5.23*Vnormupper
       −54.42[(h²/2)V_i_normupper+(h³/6)*137*C_V].
At original h=.004 the rigorous outward bounds (orientation V_J,V_β stated):
 **p_h(V_J;b)>0.07727, p_h(V_J;c)>0.06619;**
 **p_h(V_β;b)>0.06792, p_h(V_β;c)>0.06411.**
These are true nonconservative *uncompensated* weak local mass–spin physical responses at original frame interval, not just initial curvature. For V→−V signs reverse. Exact rational arithmetic and independently auditable symbolic bounds.

## 4. Scope

This pays actual nonconservative uncalibrated physical p_h in original R3 weak base. The large leading contribution is tied to uncompensated magnetization M. Independent uniform field compensation to M=0 exactly cancels this anchor, leaving much smaller signed residual. Cannot subtract unrelated conservative field bounds to conclude compensated sign: cancellation requires tighter joint response bounds or gauge-invariant residual. Nor infer critical family or observed b,c time-arrow J² vs Jp from physical response alone; original fixed nonzero drive and strict Gate D remain unpaid. No new integration and no protocol redefinition.
