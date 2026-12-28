# Actual density tilt: uniform complex form semigroup, D_t bounded-input moments/energy localization, and reached current test

Proof only. 原 actual parity mixture μ=ρ_s, d=(ρ+−ρ−)/(ρ++ρ−), |d|≤1, Eμ d=0. L=L_s, A=−L, Γ(u,v)=D∇u·∇v with D_X=1 in engineering coordinates. h=.004 fixed, original camera/model. This is an auxiliary reversible measure homotopy, no change to physical parameters and no simulation. Prior scalar K and energy smoothing exact, not full Gate D.

## 1. Complex density tilt, uniform analytic semigroup

For real λ near 0, μ_λ=(1+λd)μ (positive probability), P_t^λ is genuinely Markov/selfadjoint in own μ_λ and satisfies
 L_λ=L+D λ/(1+λd) ∇d·∇.
Work on fixed H=L²(μ), V=Dom A^1/2. Define M_z=I+z M_d, C_d bounded operator on closure ran A^1/2 (zero on kernel) through true form D E d ∇u·∇v, ||C_d||≤||d||∞≤1. Complex stiffness form S_z=A^1/2(I+z C_d)A^1/2. Generalized generator A_z=M_z^-1 S_z on form-operator domain.

Take θ=2π/3, w nonzero with |arg w|≤θ, sandwich by B_w=(|w|+A)^-1/2. Baseline B_w(w+A)B_w has inverse norm ≤sec(θ/2)=2 by scalar spectral geometry. Perturbation has norm ≤2|z| because |w| B_w²≤I and A^1/2 B_w≤I. Thus for |z|≤1/8, Neumann gives ||(B_w(wM_z+S_z)B_w)^-1||≤4. Define form resolvent R_form=(w M_z+S_z)^-1 by reversing sandwich. Then
 ||(w+A_z)^-1||=||R_form M_z||≤ (9/2)/|w|,
 ||A^1/2 R_form||≤4 |w|^-1/2,
 ||A^1/2 R_form A^1/2||≤4.
These are uniform in w,R and z; all holomorphic in open disk (bounded bilinear matrix products). Generalized pencil satisfies resolvent identity and defines a closed sectorial operator. Domain dense: for f∈V, real positive w, w(w+A_z)^-1 f−f=−R_form S_z f has L² norm ≤4(1+|z|)w^-1/2 ||A^1/2f||→0; then density in H and uniform wR bound yield all H. Constants mode belongs kernel, no global gap assumed.

Sectorial Dunford integral for P_t^z=e^-tA_z over rays arg w=±θ and joining arc |w|=1/t on right (orientation inverse Laplace). Resolvent C/|w| and exp(t Re w) bound by absolute integrable uniform contour after scaling w→tw; similarly A^1/2 resolvent extra |w|^1/2 gives t^-1/2. Thus
 sup_{|z|≤1/8,t>0}||P_t^z||₂→₂≤C,
 ||A^1/2 P_t^z||₂→₂≤C/√t.
Moreover on V, identity
 A^1/2(w+A_z)^-1 f
 =w^-1 A^1/2 f−w^-1 A^1/2 R_form A^1/2 (I+z C_d)A^1/2 f
gives homogeneous energy resolvent norm ≤C/|w|; same contour yields
 **||A^1/2P_t^z f||≤C||A^1/2 f||**, uniform t,z.
Closed form-domain operations can first be checked on core or truncated contour; estimates and operator closedness extend. This avoids reliance on unspecified square function or uniform actual Hess.

For real λ the form semigroup equals genuine reversible Markov P_t^λ by form uniqueness and comparable measures. Differentiation at 0 gives actual D_t=∂_z P_t^z|_0, equivalently previous ∫ P_{t-s}D∇d·∇P_s. On smooth bounded true finite-R tests equation by differentiation; elsewhere use bounded operator extension (matches scalar-K theorem). Cauchy estimates for all fixed order derivatives of time semigroup in L² and homogeneous energy are uniform for |z|≤1/16; bounds C_m ||f||₂ and C_m ||A^1/2f|| respectively. No ∇d norm needed.

## 2. All fixed Lp for true D_t with bounded f, and finite-difference energy tail

Take real forward finite difference m-th order approximant D_{t,ε}^{(m)} f=ε^-1 Σ_{j=0}^m a_j P_t^{j ε} f, with fixed coefficients satisfying Σ a_j j^k = k! 1_{k=1}, k=0,...,m, and mε≤1/16. Taylor+Cauchy gives
 ||D_{t,ε}^{(m)}f−D_tf||₂≤C_m ε^m||f||₂,
 ||A^1/2(D_{t,ε}^{(m)}f−D_tf)||₂≤C_m ε^m||A^1/2 f||
for f∈V in second. Real Markov semigroups are all bounded by M=||f||∞ pointwise. Therefore ||D_{t,ε}^{(m)}f||∞≤A_m M/ε with A_m=Σ|a_j|. For sufficiently large K/M choose ε=2A_m M/K and use L² error + Chebyshev:
 Pμ(|D_tf|>K)≤C_m (M/K)^{2m+2}.
Consequently for any fixed p<∞,
 **||D_tf||_{L^p(μ)}≤C_p M** uniformly t>0 and R. No claim L∞, nor uniform p→∞.

Let χ=χ_B(Q4)^2 smooth squared tail weight of prior true Q4 all-moment argument, B=R^η (η>0). Real μ_{jε}/μ bounded between 15/16 and 17/16, so true bounded Markov energy localization from earlier report under each μ_{jε} holds uniformly:
 ∫₀^h Eμ χ Γ(P_t^{jε}f) dt = O_{η,K}(M²R^-K).
Indeed integration by parts with weighted energy formula is identical in its own density, and χ and |∇χ|²/χ directly transferable by bounded density ratio. Then
 ∫₀^h Eμ χ Γ(D_tf)dt
 ≤ C_m ε^-2 O_{η,K}(M² R^-K) + 2h C_m² ε^{2m} E(f).
If input f bounded and in form domain with true E(f) polynomial R, choose ε=R^-L (large fixed L) and K sufficiently high. This pays arbitrary inverse power **over entire interval including t=0**. Uses homogeneous energy resolvent estimate of §1, not integrating t^-1. h=.004 fixed. True smooth camera test f (bounded detector likelihood, polynomial gradient under certified camera scaling) satisfies domain; if camera normalization/derivative growth not independently paid, keep E(f) explicit.

Also from forcing decomposition D_t =∫[-P A^1/2 C_d A^1/2P + P M_d A P], using ||A^1/2P_s||≤(2es)^-1/2,
 ||D_t f||₂≤4(2e)^-1/2 √t ||A^1/2 f||,
 ||L P_t f||₂≤(2et)^-1/2||A^1/2 f||.
These ensure actual near-endpoint products integrable.

## 3. True mixed current test: cross-energy identity, localization

For bounded true detector inputs f,g∈V, set u_t=D_{h-t} f, v_t=P_tg, w_t=P_{h-t}f. Exact (on smooth, extended by form approximation) u'=-L u−A_d w, v'=Lv, A_d=D∇d·∇.
For any nonnegative χ,
 d/dt Eχ u²v² =
 2 Eχ v² Γ(u)−2 Eχ u² Γ(v)−2 Eχ u v² A_d w
 +2 E u v² Γ(χ,u)−2 E u² v Γ(χ,v).
The uv Γ(u,v) cross terms cancel. Forcing transfer exactly
 Eχ u v² A_d w=−E d [χ v² Γ(u,w)+2χ uv Γ(v,w)+u v² Γ(χ,w)+χ u v² Lw].
No ∇d weight. For χ=1, last term |E d u v² Lw|≤M_g²||u||₂||Lw||₂ ≤C M_g² E(f) by near-endpoint bounds; first term by Cauchy with u,w energies; crossed 2u v gradient via Young absorb half E u² Γ(v), remaining C M_g² EΓ(w). Endpoint at t=h u=0, at t=0 bounded by M_g²||D_h f||₂². Integrate, use §1 energy D_s f≤C E(f)^1/2, conclude
 **∫₀^h E |D_{h-t}f|² Γ(P_tg)dt ≤ C h M_g² E(f).**
For general χ tail, endpoint also small by u L4 and χ moment. χ v² Γ(u,w) is small by localized D_t and P_t gradient energy. Last forcing Eχ u v² Lw small via ||χ u||₂≤||u||₄ (Eχ⁴)^1/4 and integrable ||Lw||₂ (∼s^-1/2). Squared cutoff ratio Γ(χ)/χ has arbitrary high fixed moments superpoly R^-K by earlier Q4/B argument; terms with Γ(χ,u), Γ(χ,w) bounded by weighted gradient and E u² Γ(χ)/χ (u all Lp) or unweighted known energy; term u²v Γ(χ,v) ≤M_g (Eχ u²Γ(v))^1/2 (E u² Γ(χ)/χ)^1/2, absorb Young. The forcing cross term χ uv Γ(v,w) similarly absorbed with χ Γ(w). Thus
 **∫₀^h E1_{Q4>B} |D_{h-t}f|² Γ(P_tg)dt = O_{η,K}(R^-K)**
if M_f,M_g,E(f),E(g) only polynomial R; constants retain their actual scaling. Rigorous via time exclusion then cutoff and dominated energy/forcing bounds; u not assumed bounded. For finite-R smooth detector test and exact d derivative, use state truncation, approximate form core and pass by preceding bounds; all mixed products paid by derived energy.

Actual V_a=b1−d G−∇d (engineering), all three terms' true L² tail separately paid by previous actual Q4/G/d calculations. Therefore
 |∫ E1_{Q4>B} D_{h-t}f V_a·∇P_tg dt|
 ≤ (h E1_T|V_a|²)^1/2 (D^-1∫ E1_T|D_{h-t}f|²Γ(P_tg))^1/2
is arbitrary inverse power. This is genuine actual current tail at frozen h, not tail-based positive witness or global EPR substitution.

The two mixed terms together by skew T are one antisymmetric time-integrated vector
 W_fg=∫₀^h [D_{h-t}f ∇P_tg−D_{h-t}g ∇P_t f] dt
(after variable t→h−t in second term); ||W_fg||₂≤ C h D^-1/2 (M_g√E(f)+M_f√E(g)). Tail test vector has superpoly small actual overlap. In core, project test solenoidally (since divμ V_a=0). If ℓ denotes closure of actual finite detector-measurable span of core projected W_fg, the exact physical source price becomes ||P_ℓ V_a||₂, without claiming it equals full EPR. One may further exploit actual physical parity/conditional Hodge within this reached span. This proves some real reached relative energy control without spatial gradient L4 of P_s(df); it does not establish p_R scaling or the actual projected V_a core bound (global norm still polynomial, not acceptable substitute). Direct V_s term and full λθ rectangle also remain.

No new physical integrations, confirmation untouched, Gate D not passed.
