# A direct cross-scale KL-ratio certificate without individual camera-KL upper bounds

Goal: quantify the scale contrast R(ξ₂)−R(ξ₁) for the same original camera protocol. This theorem does not yet provide a numerical physical scale result. Its point is to stop requiring a highly accurate, separate absolute KL upper at every scale, if common modeling errors cancel.

## 1. Hilbert representation of the exact measured KL

For each of the two scale conditions i, let p_i,q_i be the true forward/reversed densities on the same standardized observable movie C. Since reversal is an involution and q_i=R#p_i, their directed KLs agree. Set m_i=(p_i+q_i)/2 and a_i=(p_i−q_i)/2. For t∈(−1,1), put w_i(t)=m_i+t a_i. Then, using the identity ∫_{−1}^1 dt/(m+t a)=log[(m+a)/(m−a)]/a (with continuous value 2/m when a=0),

    I_i = ∫_C ∫_{−1}^1 a_i(C)^2/w_i(t,C) dt dC.

In other words I_i=||F_i||² in the common L²(dt dC) space with F_i=a_i/√w_i. This is exact Jeffreys half-divergence, not its quadratic JS approximation; no separate atanh excess is dropped.

Let c>0 be a test scaling of the signed amplitude, fixed before the held calculation. If ||F₂−cF₁||≤ε√L₁, L₁≤I₁ with L₁>0, the reverse triangle gives

    I₂/I₁ ∈ [max(0,c−ε)^2,(c+ε)^2].

This algebra never needs a standalone upper on I₁. Repeat for A and B (c may differ), and combine by interval monotonicity to bound the exact difference log ratio_A−2 log ratio_B. Divide only by the independently established positive log(ξ₂/ξ₁), including its error.

## 2. Common hidden coordinates and a conditional-null signed difference

Let ~p_i,~q_i be full-source densities on the same (H,C), with the prescribed C as the same projection. The lifts are arbitrary as long as the respective C marginals are correct. Thus they can differ between the scale conditions; it is not necessary for the two physical hidden state spaces to be identical. One construction uses a common Gaussian innovation/pullback seed H, with independent sensor noise represented as a density kernel of C given each exact physical map. Reversal acts only on the visible coordinate of this lift. The correct stationary initialization at each scale must still be certified.

Let ~w_i(t)=~m_i+t~a_i. For any measurable z(t,H,C) with ∫ z dH=0 at each (t,C), the conditional Cauchy inequality gives

    D_c = ∫ dt dH dC [~a₂−c~a₁−z]^2 / ~w₂
       ≥ ∫ dt dC (a₂−c a₁)^2/w₂.

Crucially this is a signed *difference of scales*, taken before the norm. If the common hidden error is proportional at the two scales, it is removed instead of charged twice. This is an exact certificate but a reference or approximate source may not be substituted without pricing its error. Conditional-null Gaussian tangent constructions can be reused only if they actually leave the common C projection invariant.

If for all (t,C) we certify r_−≤w₂/w₁≤r_+, define δ=max(r_−^{−1/2}−1,1−r_+^{−1/2},0). A sufficient (stronger) assumption is the same ratio bound at both full-source endpoint densities p₂/p₁,q₂/q₁; convex mixtures and projection preserve it. Then

    ||F₂−cF₁|| ≤ √D_c + c δ √I₁
    |√(I₂/I₁)−c| ≤ √(D_c/L₁)+cδ.

No individual I upper appears. The denominator adjustment must be paid; simply treating the two stationary camera densities as equal would be invalid. This uniform ratio condition is strong and is unlikely globally valid for shifted continuous Gaussian observations. It is useful for exact finite-source calibration, not assumed for the original physics.

## 3. Nonuniform alternative using conditional square-root directions

The exact representation also allows a denominator-safe comparison when no global ratio exists. For each t,C, in L²(dH) define f_i=~a_i/√~w_i, e_i=√(~w_i/w_i). Norm(e_i)=1, and F_i=⟨f_i,e_i⟩. Therefore

    ||F₂−cF₁|| ≤ ||f₂−c f₁|| + c [∫ dt dC ||f₁(·,t,C)||² ||e₂−e₁||²]^{1/2}.

Either orientation may be used; the first term can also remove exact null components after placing them in the common e₂ projection. The second term is a weighted conditional Hellinger change, not a total variation bound on the full unobserved state. Since e_i≥0, its squared norm is at most 2. Put h²=||e₂−e₁||². For any b(t)≥0,

    ∫ dC ||f₁||² h² ≤ b(t) ∫ dC w₁ h² + 2 ∫ dH dC f₁² 1_{(~a₁/~w₁)^2>b(t)}.

Moreover ∫ w₁ h² ≤ 4∫(√~w₁−√~w₂)², by adding/subtracting √w₁ e₂ and using Hellinger contraction under projection. A sharper conditional estimate may be available. Integrate in t, including near the endpoints without assuming a finite uniform score bound there. These formulas give a tail-aware route in the true common-source measure. Finite mean square follows from finite full symmetrized KL for both lifts; no assertion that the loose generic lifted path laws already have useful precision.

The previous proof of I_A<I_B is one fixed box; this theorem is intended for actual scale ratios and does not use that comparison as a slope. For A sign-lift ±active is exact in the original frozen odd-kx observation algebra, potentially cancels the leading hidden signed differences; B must retain its own permitted symmetry. We do not vary drive and claim a physical correlation-length exponent. The independent ξ,z, dimensionless protocol, finite-size, asymptotic and held confirmation requirements remain intact.

## 4. Physical common lift must respect reversible paths

The simplest shared forward Gaussian seed with q generated by reversing camera frames at the *same* seed can be a disastrously loose lift: its full signed density may be large even for a reversible physical process. Instead align latent path coordinates first. In a finite-cutoff additive diffusion with physical length τ_i and positive diffusion matrix D_i, write s=t_phys/τ_i and Y_i(s)=(τ_i D_i)^−1/2 X_i(τ_i s). Then Y_i has diffusion coefficient √2 I at both scales. Use a common reversible OU path law in these normalized coordinates with a positive Gaussian initial density. The two true stationary initial densities and corresponding drift likelihoods are separate, and must be certified. Local Girsanov, localization and nonexplosion establish mutual absolute continuity for each finite-cutoff physical path; no uniform likelihood moment is claimed from this alone. When mode counts differ, augment the smaller path by independent reversible dummy modes with the same reference coordinates and forget them in the observations. This changes no physical camera KL.

For each i define K_i(C|Y) by the actual fixed camera mode extraction, scale's independent passive calibration and Gaussian sensor noise in standardized C coordinates. K_i(RC|RY)=K_i(C|Y). With latent path multiplier P_i(Y), Q_i(Y)=P_i(RY) relative to the common reversible path law,

    ~p_i(Y,C)=P_i(Y)K_i(C|Y), ~q_i(Y,C)=Q_i(Y)K_i(C|Y).

The true reversible limit now has ~a_i=0 pointwise. One can also do the exact ±g lift for camera A before computing the signed scale difference. This avoids charging a spurious arrow of the random-source coupling. Different scale camera kernels are accommodated without identifying two physical sensors. Actual physical model, dimensionless calibration and full likelihood/initial law prices are still required.

## 5. Infinitesimal version (possible analytic preflight)

For a smooth scale parameter λ=log ξ and c infinitesimally chosen by d log c/dλ=α, set F=a_C/√w_C as above. If differentiability in the indicated L² space and positive I hold, then

    |d log I/dλ−2α| ≤ 2||∂λ F−α F||/√I,
    ∂λ F−α F=(a_C'−α a_C)/√w_C−(1/2) (a_C/√w_C)(w_C'/w_C).

The first norm is bounded by the common full-source signed derivative under ~w (and conditional null). The second is a product of conditional signed amplitude and conditional scale score, not the full scale Fisher information alone. It can be priced by a conditional-replica or Hölder bound retaining signed amplitude. This identifies the specific cancellation to seek; it is not a derivative estimate at a physical scale yet.

## 6. Exact finite interacting-chain calibration

Previous six-state sign-parity example, now two different three-valued observations A=i//2 and B=i%3. Changing active g is **not a physical ξ scan**; this tests the paired inequality on an interacting hidden process with a weak A arrow. Full and observed KL intervals are evaluated by exact rational positive series for the mixture-coordinate integral (48-decimal outward summation). The lower bound is a separately chosen leading-order visible witness, not an assumed true KL. In the g=.02→.025 example, the old independent witness/full-path ratio calculation gives R contrast [−6.699549,6.701761], while the new paired certificate gives [−.086948,.088818], about 76-fold smaller. Exact actual contrast is .00236378733. g=.02→.04 yields [−.342446,.373087]; g=.01→.0125 yields [−.043066,.043527]. We did not use the exact observed ratio to set the amplitude c: A uses c=(g₂/g₁)² by parity, B uses c=g₂/g₁ by its first-order channel. These are demonstrations of correlation cancellation, not a proof of a nonzero slope or evidence of a physical critical exponent. Display decimals are for readability; individual ratio inclusion checks are exact rational.

The updated calibration stores outward rational contrast intervals as well: logarithms are range-reduced to [1,2] and bounded by a positive atanh series. All three exact contrast intervals lie inside the paired intervals. An independent 100-case nonuniform finite matrix audit (65-digit arithmetic) checks the varying conditional square-root projection and the tail/Hellinger inequality.

## 7. Illustrative precision budget, not an actual ξ scan

For equal relative root-ratio error e=√(D_c/L₁)/c+δ in both cameras, |ΔR−(2 log c_A−4 log c_B)|≤6[−log(1−e)]. Requiring this to be less than half the illustrative ε=1 one-loop contrast (log κ)/6 gives e<1−exp[−(log κ)/72]. Using the original fixed-box strict lower bounds only as a cost yardstick, κ=1.25 would need e<.00309442; with zero denominator cost, D_A<1.216e−14, D_B<3.227e−10 nat. If half the root error budget is spent on denominator adjustment, the allowable signed difference square is one quarter as large. κ=2 or 10 are tabulated in budget.json. This is a demanding target: the synthetic calibration demonstrates the structural possibility of cancellation, not that the true physical signed difference achieves this budget. The actual development ξ path must be separately calibrated under pages/10.md, including fixed bare nonzero g/u, passive noise, equal resource, independent ξ and τξ. No confirmation set read, no new physical KL or Gate D claim.
