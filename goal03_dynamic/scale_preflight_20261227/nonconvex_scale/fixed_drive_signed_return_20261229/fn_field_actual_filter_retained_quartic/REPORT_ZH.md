# True thin-shell posterior: retained quartic dissipation, marked fast energy and nonlinear gain BMO

Original actual M1 fixed drive, same actual forward sign arm, analytic high H supported inside sufficiently thin OUTER shell of original cutoff. Assume old sharp shell theorem r_R/R²≥−1 (or proven adequate margin); not arbitrary rectangular high with kinetic positive only. n_H=O(R²) fixed-width strip. All posterior statements condition on actual continuous low-history (not clamped law); no physical acquisition.

## 1. Retain a positive part of actual quartic Hessian in shell contraction

Archived shell/theorem.md (SHA cc4a1f3ca92f8c9319c4bf579a776796c1281077c0e8b57b51f54904b1fb069a) gives, on original outer-shell increments v, R^-2 Jacobian quadratic
    −9||Dv||²−r̃||v||²−ũ/2||ψv||²+18 g̃∫v Dψ·Dv,
and |∫vDψ·Dv| ≤(3.66+oδ(1))||ψv||||v|| uniformly over arbitrary full field, both signs. Instead of spending entire quartic term retain 1%: completing square against 99% costs 7.81231392/.99=7.89122618...; limiting kinetic−mass margin for r̃≥−1 is 9−1−7.89122618=.10877381. Choose sufficiently thin fixed proportional δ0, retain e.g. Λ=.05R² and true quartic coefficient .01 u_R/2. This is after actual engineering rescaling (ũ=u_R/R, ψ=φ/√R). No arbitrary amplitude assumption.

For same low L and high center z, δ=H−z, Φ_z=L+z, integrate Jacobian along segment Φ_z+θδ:
    δ·[b_H(L,H)−b_H(L,z)]
      ≤ −Λ||δ||²−(.01u_R/2)∫space∫₀¹(Φ_z+θδ)²δ²dθ.
The quadratic 1D integral ≥(a²+d²)/16 (matrix [[1,1/2],[1/2,1/3]]−I/16 PSD), hence
    **≤ −Λ||δ||²−c_* u_R ℰ_z(H), ℰ_z=∫(Φ_z²δ²+δ⁴), c_*=1/3200.**
Safe for every actual full field and all centers; δ remains in old shell. Unlike a pointwise bound on ∆φ, this uses actual sharp Galerkin shell product estimate. No claim r̃ envelope formally verified for the full critical family.

## 2. Stationary optimal p-loss energy and true optimizer gain

Use previous fn_field_actual_filter_central_moments with regularized polynomial f_z(H)=(||H−z||²+η)^(p/2), p even, q=||δ||²+η, V_p,η=inf_z π f_z. Hessian_z H_z≥pη^(p/2−1)I, optimizer satisfies π q^(p/2−1)δ=0. Conditional KS plus stochastic optimizer yields exactly
    dV = [π L_H f_z−(1/2)Tr(G_z^T H_z^-1 G_z)]dt + k_z dI,
with G_z=∂_z k_z=−p Covπ(q^(p/2−1)δ,b_L)/sqrt2. The retained nonlinear contraction now gives
    π L_H f_z ≤ −pΛ V +p(n+p−2+Λη)V^(1−2/p)
                   −p c_* u_R π[q^(p/2−1) ℰ_z].
Actual stationary expectation and Jensen:
    Λ EV+c_*u_R Eπ[q^(p/2−1)ℰ_z]+(1/(2p))ETr(G_z^T H_z^-1G_z)
       ≤(n+p−2+Λη)(EV)^(1−2/p).
Combined previous bound EV≤[(n+p−2)/Λ+η]^(p/2) yields, η→0,
    **u_R Eπ[||δ||^(p−2) ℰ_z] ≤ C_p n(n/Λ)^((p−2)/2)**.
True p-loss optimizer z_p; use Fatou after regularization and center convergence. Proof uses actual strong contraction, no Gibbs measure. For p2, optimizer is exactly m=πH, no regularization needed. n=O(R²), Λ≈R², u_R≈R give Eπ ℰ_m≤CR, so actual physical δ_phys=δ/√R obeys
    **Eπ∫δ_phys^4 ≤ C/R, Eπ∫Φ_m,phys² δ_phys² ≤ C/R.**
This is not full H amplitude nor spatial field moments of the conditional mean. It is a genuine central thin-shell improvement. In particular clipped large-field central power Eπ∫δ_phys² 1_{|δ_phys|>A}≤C/(R A²), no unprojected full L6 claim.

## 3. Turn stationary loss dissipation into actual low-history weighted fast Carleson bounds

For fixed p and η small/zero, envelope drift also ≤C_p Λ (n/Λ)^(p/2) after optimizing V. V_q≥V_p^(q/p) for q≥p by infimum+Lp monotonicity (use same regularization). On time window [−T,0], optional stopping at large V_q, stationary EV_q=O(1) in thin shell, yields
    P(sup V_p>R^ε) ≤ C_q (1+Λ T) R^(−ε q/p).
No Lp maximum assumed independent of observation; this uses actual nonnegative semimartingale with bounded drift upper. For T=O(logR/R²), or fixed .016, q arbitrarily large fixed makes exception arbitrarily polynomially small. Include finite list of p-loss stops in common τ*. This is not uniform all p at once.

Let k(s)=exp(κ s), κ=cR² positive deterministic, t∈[−T,0]. On good stopped interval where V_p≤R^ε, multiply exact loss inequality by k and integrate from any low-history stopping τ to 0∧τ*. Endpoint nonnegative, derivative k'=κk:
    E_τ ∫_τ^{0∧τ*} k(s)[p c_*u_R π q^(p/2−1)ℰ_z + (1/2)Tr(G_z^T H_z^-1G_z)]ds
      ≤ V_p(τ)k(τ)+∫ k C_p(n+ΛR^ε+κR^ε) ≤ C_p R^ε.
Interpret zero if already stopped. Constants uniform in τ. For normalized kernel k_R=κ k, this yields a conditional future compensator bound on stopped nonnegative energy A(ds)=k_R(s)πℰ_m ds for p2: ≤C R^{1+ε} (since κ/u_R=O(R)).

For true bounded low-history mark u_s martingale, Eu²≤Cp_B², Carleson estimate implies E∫ u_s² dA_s ≤ C R^{1+ε} E sup u_s² ≤C R^{1+ε} p_B². Proof layer cake: for threshold x, first stopping τ_x at |u|>x, ∫1_{|u|>x}dA≤1_{τ_x exists}∫_{τ_x}^0 dA; integrate 2x dx and Doob L². Same for v_s with J_B², and paired Cauchy for |u_s v_s|. Remove good stop using arbitrarily polynomial small exception and crude finite-order engineering polynomial radial moment bounds for energy (all global full field Z moments O(R^q) already proven; conditional moment/optimizer and finite Fourier Bernstein give polynomial bounds). If p_B,J_B independently have finite-power lower, arbitrary choice ε>0 then implies
    ∫ k_R E[|u_s v_s| πℰ_m] ds ≤ C_ε p_B J_B R^(1+ε),
or physical version divide R²:
    **∫ k_R E[|u_s v_s| π∫(Φ_m,phys² δ_phys²+δ_phys⁴)] ds ≤ p_B J_B R^(−1+o(1)).**
Without finite-power lower explicitly retain tail addend, do not claim relative smallness. This is an actual low-history result, not path tilt of optimized stochastic posterior with unpriced covariance.

For additional conditional norm² factor in covariance, clip ||δ||²≤R^ε, or π||δ||²≤R^ε. Actual arbitrary fixed high central moment from previous proof bounds exceptional event arbitrarily polynomially (even underlying high-state draw conditional on low). Crude finite-R polynomial moments of ℰ_m and central powers pay tails by Hölder, hence can include factors (||δ||²+π||δ||²) in same estimate at R^(o(1)) penalty. Independent conditional replicas also allowed because π moment products can use same clipping and conditional Jensen; no independent actual low histories assumed.

## 4. Genuine nonlinear center gain H¹–BMO pairing

Observation Hessian H_z≤p(p−1)π q^(p/2−1) I. Denote C_p=Covπ(q^(p/2−1)δ,b_L). Tr(G_z^T H_z^-1G_z)≥ p ||C_p||²/[2(p−1)π q^(p/2−1)]. On good V_p≤R^ε, denominator≤R^ε (up to fixed constants). Therefore previous conditional compensator gives
    sup_τ E_τ ∫_τ^{0∧τ*} exp(2κ s)||C_p||HS² ds ≤ C_p R^(2ε).
Use 2κ kernel directly in envelope; no future-adapted matrix test. Every bounded deterministic contraction of this **actual nonlinear radial center gain** thus gives a martingale with BMO norm R^ε. For same-film product Q=E[UW|full past], root tirg_actual_full_product_H1_gain gives low innovation H¹≤Cp_B J_B log(1/(p_BJ_B)). Fefferman paired bracket with stopped radial center gain gives
    **|E∫ e^(κs) C_p·G_Q| ≤ p_B J_B R^o**
for compatible scalar/directional contraction with op norm O(1), and all constants explicit in p,ε. Bad-stop fee controlled by arbitrary polynomial tail plus polynomial moments of C_p and higher BDG moments of bounded Q martingale (finite-power lower). This is an actual pJ gain result: at p2 C2=Covπ(H,b_L); at p4 C4=Covπ(||H−z4||²(H−z4),b_L) with actual Fréchet p4 center, not necessarily conditional mean. It does NOT imply the gain of arbitrary anisotropic centered quadratic h_i or its mixed cubic (R−v)Mδ, which cannot be obtained from radial C4 without additional anisotropic loss/dissipation control. No claim whole H_t mixed innovation paid. 
