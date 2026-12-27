# Matrix-free passive Hodge corrections with polynomial-exact Mehler integration

Original R3 passive Gibbs, physical active drift per unit g, external source unchanged. This develops rigorous algebraic gradient-error pricing and tests it on actual passive Gibbs draws. No finite-drive KL or cross-scale slope is reported.

## 1. Gradient projection error via physical weighted skew divergence

Let B0=∇log μ, L=Δ+B0·∇, b=Π|∇space X|². True h solves Lh=div_μ b. For any explicit odd scalar hbar and skew real matrix field F, define row divergence δ_μ F=div F+F B0. The identity div_μ δ_μ F=0 follows by double distributional divergence of the skew weighted matrix. Thus if
    b=∇hbar+δ_μ F+R,
then ∇(h−hbar) is the L²(μ) gradient projection of R, giving
    ||∇(h−hbar)||_(2,μ) ≤ ||R||_(2,μ).
This is sharper than pricing the scalar residual d−Lhbar, which differentiates all high-frequency errors. It is valid for polynomial fields with actual Gibbs tails and closure of smooth test gradients; no changed dynamics or Gaussian assumption. The prior L4 gradient bound and second score error still require additional estimates.

For trial F=∑ P_j F_j, with invariant even polynomial multipliers P_j, δ_μ(P_j F_j)=P_j δ_μ F_j+F_j∇P_j remains exact divergence-free. Joint least squares on actual independent Gibbs draws can select gradient and skew trial coefficients. Script passive_hodge_trial.py: four fixed-v2/free-h and linear/full skew fits. Common 768 held physical draws: fixed old h+linear F residual RMS 1.52037 (scalar Poisson residual 10.6401), full joint residual1.39570 (scalar 9.87310). This is a point diagnostic of the *vector residual* whose true RMS bounds gradient error, not a numerical certificate.

## 2. Exact Gaussian Hodge of the physical quadratic drift

Auxiliary Gaussian γ_m=N(0,(m+K)^-1) is only an algebraic reference, not the physical stationary law. q_i=m+K_i. For each zero-sum real Fourier triad i+j+k=0, B_i=(K_j+K_k−K_i)/2 is the coefficient of output −i. Let p=(q_i B_i+q_j B_j+q_k B_k)/(q_i+q_j+q_k). Define F0 by
    (F0(X)v)_{-i}= ∑_(j+k=-i) f_ij X_k v_j,
    f_ij=−2(B_i−B_j)/(q_i+q_j+q_k).
This is skew in the underlying orthonormal real coordinates. For the cubic scalar gradient h0 the coefficient is p/3, with linear uniform coefficient minus div F0 at zero output; Gaussian row divergence δγF0=F0(−qX)+div F0. Direct triad symmetrization shows b=∇h0+δγF0 including the constant linear-gradient/divergence cancellation. The fixed rational/mass-specific algebra is audited against v2 cubic potential features and independent skew tests.

Physical B0=−q X+C, C=(m−1)X−ΠX³/6. Therefore
    b=∇h0+δ_μ F0+R0,       R0=−F0 C.
This residual is at most quartic. A second exact Hodge of R0 under γ gives a matrix-free correction.

## 3. Gaussian one-form resolvent

Let Lγ=Δ−qX·∇ and vector W=(−Lγ+q)^−1 R0=∫_0^∞ E_t P_t^γ R0 dt, E_t=diag(e^(−q_i t)). Define h1=δγ W=−div W+qX·W (scalar adjoint), and F1_ij=∂_i W_j−∂_j W_i. Direct differentiation verifies
    (−Lγ+q)W=∇h1+δγ(row) F1.
Thus physical decomposition becomes
    b=∇(h0+h1)+δ_μ(F0+F1)+R1,       R1=−F1 C.
No giant Fourier polynomial tensor is needed. Only F1 C is required to price the residual, evaluated as DW^* C−DW C. The scalar correction and gradient are explicit too, see section 5.

Write Y=E_t X, v_k=(1−E_t,k²)/q_k, α=m−1−(∑ v_k)/2. Mehler expectation of F0(X) C(X) is exactly
    A_t(X)= F0(Y) C_t(Y) + s_t [α e0−ΠY²/2],
    C_t(Y)=αY−ΠY³/6,
    (s_t)_{-i}=∑_(j+k=-i) f_ij v_k.
Proof: F0 is linear, use Gaussian integration by parts E[ξ_k C_j(Y+ξ)]=v_k E ∂_(−k) C_j, and conditional field variance ∑v_k is spatially uniform. Hence W=−∫E_t A_t dt. For DA on Y, product derivative F0(w) C_t+F0(Y) DC_t[w]−s Π(Yw). Its adjoint is the direct triad contraction (F0'[·] C_t)^*w plus DC_t[−F0(Y)w]−Π[Y(s w)]. Both evaluated with Fourier transforms and triad loops, no dense tensor. In passive_mehler_hodge.py two resolutions of ordinary Mehler integration compare 96 independent passive Gibbs fields. For masses 1.75/2.5/2.974/3.5, held R0 RMS 3.751/2.093/2.095/3.026; R1 RMS .48589/.22140/.14378/.12002. The gradient-projection residual for m=3.5 falls by ~25×, even though old scalar residual was ~10. Numerical integration not by itself certified.

## 4. Polynomial-exact Gauss–Jacobi quadrature (not generic numerical integration)

Because Fourier K_i=9 s_i, integer s_i≤9 at R3, introduce u=e^(−9t), z=e^(−m t). Then E_t=z diag(u^s_i), v_i=1/q_i−z²u^(2s_i)/q_i. The differentiated integrand for F1 C decomposes *exactly* into z³P3(u)+z⁵P5(u), polynomials of degree at most 27 and45. Separate α=α0+z²α2, s=s0+z²s2; use Y=diag(u^s)X and w=diag(u^s) C(X), extract linear/quartic parts as in code. Differential outer factor contributes final z. Therefore integrate
    (1/9) ∫_0^1 u^(p m/9−1) P_p(u) du,   p=3,5.
Gauss–Jacobi with 14 and23 nodes respectively integrates **every coefficient exactly in exact arithmetic** (degrees 27 and45); mass m rational means power moments are exactly 1/(p m+9 k). This is not a timestep approximation or a convergent series truncated by fit. Node/weight evaluation and arithmetic in current code are floating, still require outward certification.

Independent 192 newly sampled physical passive Gibbs fields at m=3.5 (seed618): R0 RMS3.04331, R1 RMS.1203185, R1 L4 .23005. Increasing both quadrature rules by four nodes matches first 24 fields within 1.13e−15; ordinary Mehler fine rule matches within 8.33e−10. Direct moment check all degrees against rational analytic moments. Independent matrix-free derivative finite-difference and adjoint tests at each mass. These results do not give a rigorous numerical upper on any moment, but the exact polynomial formula removes uncontrolled quadrature truncation as a mathematical issue.

## 5. Explicit h1 and ∇h1 without Hessian trace loops

For each t, W integrand −E_t A. Thus δγ W integrand
    −⟨qY,A⟩ + tr(E_t² D_Y A).
Let c0=∑_i e_i² f_i0, T_k=∑_(i+j=-k) e_i² f_ij, ssum=∑_i e_i² s_i (e_i=E_t,i). Then
    tr(E_t² D_Y A)=c0 (C_t)_0 − 1/2 ⟨T Y,ΠY²⟩ − ssum Y_0.
First term differentiates F0, second differentiates cubic C_t (linear part trace cancels by skew), third differentiates Mehler cross. Its gradient follows ordinary product rule:
    c0(α e0−ΠY²/2)−T ΠY²/2−Π[Y(TY)]−ssum e0.
For h1 gradient multiply by E_t and add −q A−DA^* qY. Scalar/gradient integrands split into z^p P_p(u) with p=1,3,5; p1 is uniform linear term and integrated analytically, p3/p5 same polynomial-exact Jacobi as above. Script passive_mehler_potential.py implements this and verifies complete real-coordinate trace of one t integrand independently against 123-direction finite differences (error1.87e−10), scalar gradient directional error1.28e−8, floating. On independent seed619 192 physical Gibbs fields h1 RMS1.2935 vs h0 66.49; full gradient RMS121.61, centered hidden gauge h+41.2 B00 RMS8.472. This yields an explicit improved hbar suitable for actual camera score. Its true gradient error is bounded by the true RMS of R1; no arbitrary scalar residual extrapolation.

Next: price polynomial residual moments outward (or apply another exact Hodge correction), then build the second Poisson potential using centered first gradient. Current raw score variance and finite-g Taylor error still far from scale gate. Do not claim that .1203 RMS is a rigorous gradient bound, nor a physical KL. No new field or confirmation.

## 6. Exact scalar Poisson residual without divergence differentiation

There is a further identity. Since C is a gradient, for every skew F,
    div_μ(F C)=−(δ_μ F)·C
(the Hessian-of-C potential contraction vanishes). Then r=d−L(h0+h1)=div_μ R1=(δ_μ F1)·C. Because δ_μ F1=R0−∇h1+F1 C, and both R0=−F0 C and F1 C are pointwise perpendicular to C,
    r = −∇h1·C.
For order zero, r0=(b−∇h0)·C. At every subsequent exact Gaussian Hodge step R_{j-1}=−F_{j-1} C and the new residual similarly r_j=−∇h_j·C. This gives both scalar and vector moment prices at the same quadrature cost, no differentiation of a high-dimensional residual tensor. The scalar identity supplies the L4 residual needed in the earlier reverse-Poincare estimate, while the vector identity supplies the sharper L2 gradient error.

Actual physical passive Gibbs held seed620, 256 new fields: r0 RMS14.37485, L4 20.2624; r1 RMS.4946215, L4 .9923951 (29.06× RMS, 20.42× L4 reduction). R1 RMS.109469 (consistent with earlier .1203). Independent full 123-coordinate sixth-order stencil of div_μ R1 on one field, absolute agreement6.22e−15 (degree≤6 polynomial; floating). These remain empirical moment diagnostics, not outward bounds. 

## 7. Second-score gradient precursor

For centered gauge h_c=h+c B00, a=b−∇h (unchanged). Let improved hbar=h0+h1, hbar_c=hbar+c B00, abar=b−∇hbar, F*=F0+F1. Since abar=δ_μ F*+R1, product identity yields
    hbar_c abar = δ_μ(hbar_c F*) + R_ell,
    R_ell = −F* ∇hbar_c + hbar_c R1.
Thus we can fit the second Poisson potential against the much smaller vector R_ell rather than the large hbar_c abar. The physical target L ell_c=div_μ(h_c a) is unaltered. Exact gradient projection error for fitted ellbar is bounded by ||R_ell−∇ellbar−δ_μ F_corr||₂ plus the separately priced product error
    ||h_c a−hbar_c abar||₂ ≤ ||h−hbar||₄||abar||₄ + (||hbar_c||₄+||h−hbar||₄)||∇(h−hbar)||₄.
Use newly cheap r1 and actual residual norm to price first error when outward moments become available. This specifies the next computation, not an accepted second potential or coefficient.
