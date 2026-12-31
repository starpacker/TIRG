# R159 — True population sign on the deterministic low Schur sector through β=.15625; independent replay of new collaboration certificates

31 December 2026. Original M1 zero external field, fixed physical drive, original sharp sphere. This round incorporates **verified source evidence only** from the independent collaborator branch at ffb67b3765ca251b156e8258134a3bb58499cbb0 without merging it or contacting the collaborator. No new physical acquisitions, no confirmation access. The actual population result below is for deterministic low test vectors, **not** all state-adaptive low tangents; original Gate D remains INCONCLUSIVE / NOT PASSED.

## A. Independent re-execution of the new collaborator certificates

The upstream branch advanced 14 commits beyond bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce. Relevant immutable reports at ffb67b3 include:
- fixed_bias/CLOCK_GAP_ZH.md: actual unweighted long-window/true stationary moment bounds r=z−6β>1.04, Q−z²≤12.5+3.5(r−1.04), and physical response clock restrictions.
- stationary/OCCUPATION_ZH.md, PAIR_ZH.md, SAME_PATH_ZH.md: actual entropy-selected path necessary conditions, true common-noise secant gap >.04, residual spatial anti-correlation and concentration requirement.
- new_hypo/SIGNED_PATH_ZH.md, LOCAL_ESCAPE_ZH.md, ROUGHNESS_ZH.md, DOUBLE_NOISE_ZH.md: precise signed path variational formulation, exclusion of fixed physical-volume confined reflection secants, and a double-noise bracket argument forcing every fixed outer shell for extensive surviving directions.
- new_invariant/FILTER_ZH.md, INNOVATION_ZH.md, LOW_SCORE_ZH.md, SMOOTHER_ZH.md: exact true conditional filtering, score and complex-frequency identities; the dimension/rank-specific high-filter residual upper is not a full single-zero-mode bound.
- new_normal/WICK_RETURN_ZH.md, WICK_THREE_ZH.md: exact Wick coordinate algebra with a stable low-order normal-form test evolution and true remaining high-order forcing; the Wick grades are not orthogonal in the actual non-Gibbs steady law.

In a new local directory, each of the nine exact source script blobs (including clock-gap dependencies) was fetched by immutable commit, and the actual Git blob SHA recomputed: **9/9 matched**. Six deterministic scripts were executed independently, with no physical integration or data input. Results:

| Arithmetic certificate | Re-execution |
|---|---|
| check_clockgap.py | all 14 mass intervals: surplus >1.04, clock separation >8.65% |
| check_occupation.py | three strict trajectory exclusion inequalities |
| check_pair.py | all four corner guards; minimum .042699060124 >.04 |
| check_filter.py | high contraction, actual moment and rank-normalized residual bound |
| check_wick_return.py | reference radial envelopes and weighted return norm <.70 |
| check_wick_three.py | all 110 shift cells <.99, zero-mode L4 multiplier loop <.90 |

Source and log hashes recorded in REPLAY_RECEIPTS.json; exact pinned script URLs use the above collaborator commit. These arithmetic checks support the stated analytic derivations, not a substitute for peer review or an independent physical confirmation. In particular none of these reports closes the real deep shifted-criticality question. The clockgap moment proof follows R118's earlier independently audited terminal-noise/virial/Riccati structure; its new price/clock-gap/variance coefficients and all interval checks were reproduced here. We use its true stationary moment bounds below with their stated sufficiently-large-volume regime.

## B. Sharpen the R153 sign guard by retaining exact low–high orthogonality

R153 already obtained a real form lower for the true lifted gradient operator A in the true stationary μ. For clarity keep its same parameters:

    G_s=I−sK, d_s=9−6a²/s, α=(1−4s)/6, ζ=s/6, c_s=6a/s.
    λ_H=(d_s−b) k_c²−β, A0=(1−s)(λ_H−ρ),
    γ=b ζ/(b+ζ c_s²), d_L=d_s−γ(1/ε0−1)c_s²,
    W=α X²+γ(1−ε0)|∇X|²≥0.

Here b∈(0,d_s), reserve ρ∈[0,λ_H), ε0∈(0,1), s∈(.0648,.25). Project onto low physical frequencies below k_c and complementary high frequencies. After minimizing the high gradient term but **before** R153's pointwise scalar saturation, the actual form includes

    A0||h||² + ∫ W|l+h|²dy

plus low kinetic/state-gradient terms, high reserve and −β||l||_G². The high h and low l are spatially orthogonal for *every state*. R153 relaxed h pointwise and so lost this information. Instead, set u=l+h. Then <l,u>=||l||² and

    A0||h||²+∫ W|u|² = ∫(A0+W)|u|²−A0||l||²
      ≥ ||l||⁴ / [∫ |l|²/(A0+W)] − A0||l||².         (1)

The inequality is weighted Cauchy, exact for any real/complex profiles. The formally optimizing u need not respect the actual Fourier space; relaxing can only lower the guard. This harmonic bound is strictly stronger than R153's scalar pointwise saturation unless the relevant local potential is constant.

There is also an exact constrained matrix minimization in the relaxed space of all spatial L² with P_Lu=l:

    T_X = (P_L (A0+W)^−1 P_L)|_L,
    A0||h||²+∫ W|l+h|² ≥ <l,T_X^−1 l>−A0||l||².      (2)

Indeed the minimum of the strictly positive quadratic form over P_Lu=l is attained by u=(A0+W)^−1 P_L T_X^−1 l. It is only used as a lower bound for the original high-band constrained h. T_X is positive definite at each finite box and 0<T_X≤A0^−1 I. No hidden conditional field is replaced.

For deterministic l (or a random profile independent of X), stationarity and spatial translation give E T_X=t I_L where t=E[(A0+W(X(y)))^−1]. Matrix inverse convexity gives the uniform deterministic mean guard 1/t−A0. Equivalently Cauchy may be applied jointly over μ and space in (1) because l is state independent. If l is state-dependent, the expectation cannot be factored; this is the remaining issue.

## C. True population lower bound for the deterministic sector across the shallower deep candidate

Drop the nonnegative gradient in W. For Y=X² under the true stationary point/spatial measure, z=E Y and Q=E Y², weighted Jensen gives

    E[A0 αY/(A0+α Y)] ≥ A0 α z²/(A0 z+α Q).

But t≤E[(A0+αY)^−1]=(1/A0)[1−E(αY/(A0+αY))]. Inserting the size-biased bound into the harmonic expression and simplifying gives

    1/t−A0 ≥ H(A0,z,d)=A0 α z²/(A0 z+α d),
    d=Q−z².                                           (3)

The raw quartic Q is replaced by **its centered variance d** in the denominator; this exact gain is why the unadapted population form can now be signed.

Use a single common parameter choice (not fitted from the archive):

    s=.1, k_c=.98, b=.02, ρ=.01, ε0=.5, α=.1.

For every 0≤β≤.234 its high reserve and low kinetic coefficient are positive. The source verified r=z−6β>1.04, d≤12.5+3.5(r−1.04). Write z0=6β+1.04. Since 12.5−3.5 z0>0 throughout the full interval, the function obtained by substituting d=12.5+3.5(z−z0) into (3) is increasing for z≥z0. Thus

    H ≥ A0 α z0²/(A0 z0+12.5 α).

This bound uses the **actual stationary population moment inequalities**, not the retrospective R4/R5 sample moments. Exact Fraction interval arithmetic in verify_harmonic.py partitions 0≤β≤.15625 into 625 equal intervals; on each interval [lo,hi], use A0(hi), z0(lo), and compare to hi. All **625/625** intervals have strictly positive margin; smallest certified margin exceeds .0023359:

    β=.15625: A0=2.57138028, true H≥.15873007478 > .15625.
    β=.234:   A0=2.50140528, true H≥.20291120834 < .234 (insufficient).

Therefore at β up to .15625, including that actual deep negative candidate, **the deterministic low Schur form has a strict uniform positive real-part lower** for all deterministic low spatial vectors (which includes every normalized zero/long-wave Fourier coordinate). See (1)–(3), plus nonnegative low gradients and −β||l||²_(G_s)≥−β||l||². The high component may be arbitrary correlated field-dependent h solving the true high resolvent equation; its dependence is not dropped. This is a true population sign result, not the R158 nominal sample result. High cutoff .98 is a mathematical proof split, not a changed physical cutoff or experiment.

At β=.234, this *X²-only harmonic moment certificate* cannot yet pay the negative mass. In fact even with the most favorable relaxed A0=(1−s)(9−6a²/s−β) (cut at maximum, zero reserve, no active gradient cost), at the allowed boundary moments z0=2.444, d=12.5 its optimum over .0648<s<.25 is <.2071, as certified by 1852 rational intervals. Since these moments satisfy the currently certified inequalities, those moment constraints alone through this scalar formula cannot certify β=.234. This is a limitation of the selected moment-only formula; the actual stationary moments may be stronger and the omitted positive gradient/matrix terms may close it. It is not a physical counterexample.

## D. Extra positive matrix Jensen term: a targeted further static statistic

The inverse identity with \bar T=E T_X=tI is exact:

    E T_X^−1−(E T_X)^−1
       = t^−2 E[(T_X−tI) T_X^−1 (T_X−tI)]
       ⪰ A0 t^−2 E[(T_X−tI)^2].

Consequently for deterministic l (unit L² norm) the lower guard strengthens to

    1/t−A0 + (A0/t²) E||P_L[((A0+W)^−1−t)l]||².    (4)

This is a positive variance term of the **actual projected reciprocal local restoring weight**, not a Gaussian or independent-site estimate. For l=constant e_0, it is the actual low Fourier power of the reciprocal-weight fluctuation. At β=.234 with the above fixed parameters, the moment-only t upper is 1/(A0+.20291120834)=.36977920458. If the additional projected variance at worst t is strictly greater than .00169944, then (4) pays .234 in the deterministic uniform direction. The use of worst t is conservative because both reciprocal terms decrease with t for positive t and fixed variance. This is a concrete target for a rigorous actual stationary projection-variance bound. It may also be investigated descriptively in available static full-field data, but no such data were acquired or read for this round.

The remaining principal deep bottleneck is still *state-adaptive* l(X): E T_X factorization and the deterministic inverse Jensen step cannot be applied under an arbitrary l-dependent weighting. The positive deterministic sector through β=.15625 is a new strict partial result, not a uniform full semigroup gap: even at that candidate the mixed low state-dependent sectors can compensate the deterministic response. The collaborator's actual occupation and signed-path bounds explicitly allow the necessary correlations. The true low susceptibility, shifted criticality, full physical clock and Jp dominance are not closed.

No external field, protocol change, new simulation, or confirmation. Gate D remains INCONCLUSIVE / NOT PASSED.
