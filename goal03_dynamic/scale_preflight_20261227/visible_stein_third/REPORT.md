# Conditional Stein lift of the actual visible drift: remove the unknown direct score

Original fixed 123-mode continuous active stationary model, six clean camera-A field coordinates. No new physical trajectory, confirmation, KL, gate, or scaling result.

## 1. Exact identity before pricing
Write r=dμ/dγ for the unchanged centered Gaussian γ=N(.824 e0,Q^-1), Y=OX, and πμ the conditional hidden expectation given Y. Split the actual drift B=−Q(X−.824e0)+D. The physical stationary velocity is v=D−∇log r. Hidden integration of the density-score identity shows

    S(Y)=πμ Ov=πμ OD−∇Y log r_Y(Y),  div(μ_Y S)=0.

The gradient term is orthogonal in L²(μ_Y) to the projected physical current. Thus for **any fixed visible polynomial potential** ψ,

    ||S||²_μ = <S, πμ OD−∇Y ψ>_μ ≤ ||πμ OD−∇Y ψ||²_μ.

The third Hodge certificate gives ∇log r=G+s, G=C+P+S_third, s=−(T+P+S_third)=R0/2+e. Here S_third is a full-field gradient, not the projected velocity S(Y). The exact previous global ball has ||s||_2,μ≤.008325572125495410659, ||e||_2,μ≤.004162786062747705330. The new strategy **does not price the direct visible score discrepancy s**, which is absorbed exactly into a visible gradient. Instead choose a hidden Gaussian Stein map M with δγ,H M=OD−V0 (V0 purely visible). Under actual μ,

    πμ OD=V0+πμ M G+πμ M s.

Cutoffs and finite moments justify hidden integration by parts; score has true L² by the previous certificate. For a Wick word H with coefficient x and hidden multiplicities n_i, assign M_ki(H without one i)=x n_i/(Σ_j_hidden q_j n_j), for each hidden i. Indeed the Wick divergence raises each hidden word by q_i, and the sum recovers x. This is the Gaussian quadratic-minimal division for that word: its contribution to the M Frobenius energy is mass(H) Σ_i q_i m_i²/n_i subject to Σ_i q_i m_i=x. Orthogonality of different Wick words gives global minimum over this hidden divergence allocation. No Gaussian-equals-physical step.

Let V1=V0+πγ (M G), R_h=MG−πγ MG. The visible Gaussian Hodge split V1=∇ψ+J1 is exact on the finite visible word space. Therefore

    ||S||²_μ ≤ ||J1+πμ(R_h+M s)||²_μ.

One can further move MR0/2 into the explicit polynomial so only Me needs scoring. This replaces the direct unknown score by an error multiplied by M, but the true conditional residual R_h must still be controlled (e.g. further hidden Stein correction). A Gaussian norm of R_h must not be treated as its actual conditional norm. This identity is static, not a five-frame upper.

For W=πμ OD−∇ψ, appropriate polynomial moment bounds give the useful capped test estimate
    |μ W·M s| ≤ ||s||₂ sqrt(b||W||₂²+||( ||M||_F²−b)_+||₂ ||W||₄²).
It follows by conditional projection, ordinary Cauchy, and splitting the squared Hilbert-Schmidt norm at b. No unproved fourth moment of the score is assumed. A route to a certified upper is to solve the conditional Stein equation with explicit G as drift correction under the Gaussian measure; residual R_h is itself hidden-centered. This must be tested rather than iterated with a large crude norm.

## 2. Exact first polynomial in the original interacting model
For three positive Fourier modes a,d,c respectively, M has 3160,2942,2407 nonzero entries (also their conjugates), with all 17,018 directed entries individually satisfying the raising relation. The exact Gaussian Frobenius mass is .032309858737415740116 (root .179749433204713444280). Construct only the purely visible terms of M G: every hidden M leg must contract with its opposite in G, leaving arbitrary visible matchings, retaining repeated legs and signs. G uses the original rational C, exact second-Hodge P, and the grid-defined rational third-gradient S_third. The six outputs have 15 possible visible words each. The independent reverse Wick audit multiplies the visible test into M first and matches G, then divides by the test mass. All 90 coefficients including zeros agree exactly.

The visible gradient is removed by the exact Gaussian Hodge formula for each full zero-momentum word, with repeated slots included. The resulting polynomial J1 has Gaussian square norm .000001159412194061992, near the older leading-order .0000009928820939032, **but these are different objects**. J1 is a finite third-gradient conditional-projection component, not the actual current at physical drive. One initial gradient multiplicity bug failed the assertion, fixed before any result used. Independently verify the frozen coefficients against all 90 reverse contractions.

Compute |J1|² exactly, with both conjugate legs; it has 100 nonconstant Wick words. Gaussian variance <= .000000000010903657489. The inherited physical density radius .4251917227372341 implies

    μ |J1|² ≤ .000002563424459651721,
    ||J1||_(2,μ) ≤ .001601069786003008929.

This is a rigorous bound on the **explicit polynomial component under the actual stationary law**, not on S(Y). It is over 70 times smaller in squared norm than the previous entire static upper .000189530982, but no improvement in the actual static or movie KL endpoint can be inferred until the conditional error in §1 is priced. Do not claim progress on Gate D or scale slope from this number alone.

Reproduce from this directory: conditional_lift.py, audit_projection.py, price_visible_polynomial.py. Uses original checkout /tmp/tirg-active and archived third_hodge_rank4.json. Source and original dependencies are identified in their headers. No empirical matrix fit or additional physical sampling.

## 3. Hidden residual feasibility screen
On 32 already archived Gaussian development fields only, direct evaluation of the complete G field and M products yields RMS R_h=.0733746350 before conditional expectation. This is only a diagnostic, not a bound. It is far larger than the explicit solenoidal part. Thus simply applying conditional contraction and a global polynomial norm cannot be presumed sufficient. A second conditional Stein solution or reference conditional error analysis is necessary. The diagnostic implementation initially failed from a mapping variable shadowing error; the repaired run is separately logged. No physical trajectory was added.
