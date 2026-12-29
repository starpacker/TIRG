# B06/B07 — averaged actual slice witness sharpens microscopic current and inverse-norm lower bounds
2026-12-29. Original zero-field, fixed nonzero physical drive, bounded τ. Analytic continuation of 24bc8e5731b6f236ac60ed88ae5c833cac630443 (actual force-energy dichotomy; no new experiments). The witness is a mathematical full-state test, **not an original camera observable**.

## 1. Eliminate the isolated slice and its jump
Keep the exact model and notation D₀=1/V, v_q, b_q, q,η,U,G. Let t denote an auxiliary q coordinate, not physical time. For each t use
 E_t(x,η)=exp{−V[U(x,η)−U(t,η)−a(x−t)G(η)]},
 f_t(x,η)=−φ'''((x−t)/ℓ) ζ_t(η)/E_t(x,η),
 with φ a fixed smooth nonnegative bump in (0,1). Define the **signed** kernel for t≤x≤t+ℓ
 k_t(x,η)=E_t(x,η)⁻¹ ∫_x^{t+ℓ} E_t(y,η)Lf_t(y,η)dy,
 and zero outside. The exact slice identity with Fubini, proved in B06_POLYNOMIAL_ACTUAL_ZERO_MODE_CURRENT_LOWER.md, is
 Eρ[v_q k_t]=−2a ℓ⁴(∫φ) ∫ζ_t(η) G(η)ρ(t,η)dη.
The cancellation of V here is exact. Unlike the single-slice witness, average over a smooth, nonnegative, compact q cutoff χ₀(t):
 K(x,η)=∫_{x−ℓ}^x χ₀(t) k_t(x,η)dt.
Then
 **Eρ[v_q K]=−2a ℓ⁴(∫φ) Eρ[χ₀(q)ζ_q(η)G].**
The average restores a differentiable full-state test in x even though an individual zero-extended k_t jumps at x=t. The integrand on the closed interval t∈[x−ℓ,x] is smooth without extension; k_{x−ℓ}(x)=0. All supports are compact in the finite-dimensional state. This retains the exact sign instead of separately bounding arbitrary slices.

## 2. Actual low-force branch
The inherited actual uniform quartic and directional Fisher moment envelopes imply E G≥g₀>0, E G² bounded. The exact identity E v_q²=E b_q²+I_q/V²−2Λ/V gives a dichotomy as in 24bc8e5: either E v_q²≥1/V or V E b_q²≤C_b. In the latter branch take ℓ=V⁻¹/² and
 ζ_t=χ₁(∫η⁴/K₀) χ₂(V b_q(t,η)²/L₀²).
Choose χ₀,χ₁,χ₂ equal to 1 on sufficiently large fixed windows and smooth outside, so
 E[χ₀(q)ζ_q(η)G]≥g₀/2.
This follows from the actual force moment bound and the previous weighted Markov/Cauchy argument; no predetermined q slice or density lower bound. During evaluation of each f_t, t and ζ_t are held fixed.

The previous proof gives |k_t|≤CVℓ=C√V, using the uniform |Lf_t|≤CV and comparison ratio on its support. Integrating in t over length ℓ improves the global value bound **|K|≤C**. From the signed equality,
 **E|v_q|≥cV⁻² and E v_q²≥c² V⁻⁴ in the low-force branch.**
Combine with high-force E v_q²≥1/V: **E v_q²≥c_* V⁻⁴=c_* R⁻¹²**, improving the former V⁻⁵ bound. Constant independent of R in the same mass window.

## 3. Derivatives and the directional inverse norm
Here we pay the derivative cost of K rather than just its value. The support of χ₀ implies t,x,y uniformly bounded; ζ_t and derivatives are supported in ∫η⁴≤constant and |b_q(t,η)|≤C/√V. In that cylinder E_t and inverse O(1).

Put H=log E_t, F=−φ'''((y−t)/ℓ)ζ_t. Then
 E_t Lf_t=L F−2D₀∇H·∇F+(D₀|∇H|²−L H)F.
The previous force-window derivative bounds give ∇F=O(√V), ∇H=O(√V), Hess F and Hess H of operator norm O(V). For completeness, the extra η derivatives used below are bounded as follows:
- ||b'||_op=O(V) from the original multiplication Hessian ψ²/6 (the cutoff gives ||ψ||∞²=O(V)) and the projected active derivative with norm O(√V). ||b_H||=O(√V), |b_q|=O(V⁻¹/²); ∇η b_q=O(1).
- For Z4=∫η⁴, ∇Z4=O(√V), Hess Z4=O(V), Δη Z4=12(N−1)A=O(V), ∇ηΔη Z4=O(V). The scalar χ₁ composition has ∇ηΔη χ₁=O(V³/²).
- For b_q(t,η), ∇η b_q=O(1), Hessη b_q=O(√V), Δη b_q=O(V), ∇ηΔη b_q=0 (Δη C=0, ΔηA and ΔηG constant). Scalar χ₂ derivatives with respect to b_q have orders √V,V,V³/². Thus ∇ηΔη χ₂=O(V²) and ∇ηΔη ζ_t=O(V²) after product rules. In ∇ηΔF the extra q second derivative costs O(V³/²) and does not exceed O(V²).
- H is a difference of potentials at y,t times V, with y−t=O(V⁻¹/²), so ∇ηΔη H=0, ∇η H_yy=O(V), and the full ∇ηΔH=O(V).
It follows by the displayed product expression that
 |E_t L f_t|=O(V),  ||∇η(E_t L f_t)||=O(V³/²).
For example ∇η LF contains b'_η^T∇F and mixed Hess F times b, each O(V³/²), plus D₀∇ηΔF=O(V); ∇η LH has the same bound. All bounds apply up to the zero extensions of the smooth test F.

Use the representation k_t=E_t(x)⁻¹∫_x^{t+ℓ} E_t(y)Lf_t(y)dy. The η derivative from the prefactor costs O(√V)|k_t|=O(V), and the integrand derivative costs O(V³/²)ℓ=O(V). For the x derivative at fixed t, ∂x k_t=−H_x k_t−Lf_t(x)=O(V). Differentiate K under the integral; the moving upper endpoint contributes χ₀(x) k_x(x)=O(√V), the lower endpoint is zero, and each integrated derivative costs O(V)ℓ=O(√V). Therefore
 **E K²≤C,  D₀ E|∇K|²≤C** (indeed both follow from pointwise bounds).
No density derivative estimate or scalar dynamics closure has been used.

Let S_op be the actual symmetric generator, z∈(0,1], and M(z)=(v_q,(z+S_op)⁻¹ v_q). By the standard resolvent Cauchy inequality
 M(z) ≥ (E v_q K)²/[z E K²+D₀ E|∇K|²] ≥ c V⁻⁴/(1+z)
 in the low-force branch.

In the high-force branch E v_q²≥1/V, use the inherited actual direction-Fisher gradient identity E|∇(f_q/V)|²≤E|∂q b|²=O(1), and E|∇ b_q|²=O(1) from the uniform quartic envelope. Then E|∇ v_q|²≤C, and the resolvent test v_q (with smooth cutoff/form limits) yields
 M(z) ≥ (E v_q²)²/[z E v_q²+C/V] ≥ c/V for z≤1.
Both branches prove **M(z)≥c V⁻⁴=c R⁻¹² for every 0<z≤1**. This direction-specific lower bound is on the real interacting zero-coordinate source. The nonreversible slowdown criterion needs an *upper* bound O(1/V) on M(1/(VS)); the present lower does not contradict that and cannot decide criticality. It does not imply the exponent 12 is physically sharp. Neither signed witness nor K belongs to the original camera information set.

## Next acceptance debt
To answer negative mass, analyze the signed full-force cancellation Λ−B₀=1/(VS), old-prefix score mean pairing, and actual directional inverse energy at possible divergence of VS. These polynomial nonvanishing bounds prevent pretending that the actual q current is exactly zero, but do not decide the critical point or finite noisy movie. Gate D OPEN.
