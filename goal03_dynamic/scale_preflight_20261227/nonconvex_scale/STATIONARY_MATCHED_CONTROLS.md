# Stationary matching: exact reflected mixing refinement and innovation controls

Original 257-mode fixed-UV candidate at κ=4/3, bare rescaled r'=-1.25 and external uniform source zero. No confirmation set or camera modification.

## 1. Exact stronger reflection-coupling rate

Starting from the independently verified polynomial drift upper b(r)=5r/4−r³/18 and radial diffusion coefficient 2√2, use an increasing concave C¹ function f with piecewise linear derivative on r_i=i/20, i=0,...,140. Its derivative is a positive nonincreasing rational vector d_i/10¹², equal to 1 at zero and constant d_140/10¹² outside r=7. Thus f is piecewise quadratic. The comparison 4 f''+b f'+λ f≤0 involves a quartic polynomial on each cell. A linear program proposed the slope vector using sufficient Bernstein coefficients; all actual certification is rational.

For λ=3/50 the 700 exact local Bernstein coefficients are negative (maximum −2398076999/24000000000000000). Outside r=7, f≤r and d_140(c r²−a)≥λ. The function C¹ with locally absolutely continuous first derivative suffices in the generalized Itô formula (no derivative jump/local time). The killed reflected-distance process, synchronized after meeting, consequently satisfies
    E f(R_t) ≤ e^(−.06 t) f(R_0),
    W1(P_t(x),P_t(y)) ≤ 10.949347106 e^(−.06 t) ||x−y||.
This improves the prior conservative exact rate .024552741 by 2.44×, with a slightly better prefactor. For example the time sufficient for a 1e−3 reduction in W1 is 155.02 rather than 381.17 in rescaled physical time. Neither time is an estimate of actual autocorrelation or a useful high-precision KL burn recommendation. Proposal and verifier are separate: verifier reconstructs the five Bernstein coordinates by exact rational interpolation, not the proposal's coefficient-assembly code. The failed higher rate LPs are sufficient-certificate search failures, not sharp spectral limits.

## 2. Why a single constant recentering cannot restore exact stationary Z2

For the physical active drift with arbitrary constant external h, write X=b+Y. Orthogonal Galerkin projection Π commutes with the real Fourier symmetry; the even and odd parts of B_b(Y) under Y↦−Y are
    O(Y)=−KY−(r'+u'b²/2)Y−(u'/6)ΠY³,
    E(Y)=h−r'b−u'b³/6 + g'Π|∇Y|²−(u'b/2)ΠY².
Suppose the actual unique stationary density in Y were even. The Fokker–Planck equation splits by parity: the odd drift O and Laplacian preserve even density while div(Eρ) is odd, so both equations must vanish separately. The O-only stationary law is the unique normalizable Gibbs density ρ∝exp(−V), V=½〈Y,KY〉+½(r'+u'b²/2)||Y||²+(u'/24)∫Y⁴. Then the even-flow equation forces the polynomial identity div E−E·∇V=0. The degree-five part gives
    〈g'Π|∇Y|²−(u'b/2)ΠY², ΠY³〉=0 for every Y.
Set Y=t constant; the identity implies b=0 (u'>0). Now set Y=t+q with any fixed nonconstant real retained Fourier mode q. The coefficient of t³ in the degree-five identity is g'∫|∇q|², nonzero for g'≠0. Contradiction. Thus no constant shift and no constant field h can restore *exact finite-cutoff stationary sign symmetry*. This is independent of negative/positive bare r. It does not deny emergent critical symmetry, nor prove that the original h=0 trajectory fails to approach a critical scaling regime. It means that recentering cannot be justified as an exact symmetry restoration, and active critical-manifold calibration must be genuinely checked.

An immediately useful calibration identity: for z=X_0, its stationary marginal p(z) has zero one-dimensional current (integrable natural tails), hence
    ∂z log p(z) = E[B_0(X)|X_0=z].
Writing X=z+q with spatial mean(q)=0,
    B_0=−r'z−u'z³/6−(u'z/2)||q||²−(u'/6)∫q³+g'〈q,Kq〉+h.
This is exact even though the joint field is nonreversible. Conditional means are with respect to the *actual stationary law*, not the stationary law of artificially clamped q-dynamics. That distinction prevents a cheap erroneous Hartree calibration.

## 3. Independently tested exact-zero-mean innovation controls

For the lag-one, time-averaged invariant estimator H of the fixed implicit numerical kernel, define predictable features based on X_j and the fresh standard real Fourier Gaussian innovation z_j. For example δz=c_0 z_0 and (X_0−b)δz and (X_0−b)²δz, shell cross products mean Re(X_k* c_k z_k), shell mean (|c_k z_k|²−c_k²), zero-mode δz²−c_0². Every feature has exact conditional mean zero given the preceding coupled filtration. Sum only over a deterministic base interval and divide by interval length. M has E M=0 regardless of starting law, coalescence, numerical discretization or approximate implicit solve. A coefficient fitted on independent training paths and frozen for held paths therefore preserves exact expectation of H−MP (conditional on training). The connected S0 uses the independent U-statistic for squared mean, not a biased square of the sample mean. The two-level round launched afterward uses exact coupled OU innovations, and each marginal lag corresponds to the same physical duration; results pending.

Fixed h=.008, r'=-1.25, k=1.2,m=4, 24 training pairs seed 202612270572; 32 held pairs seed 202612270573. All pairs coalesced; training included nonzero observed correction while held corrections happened to vanish. Coefficients are ridge-fit on six generic innovations only. Held rows:

| quantity | raw estimated SE | controlled estimated SE | empirical variance ratio |
|---|---:|---:|---:|
| centered zero mean | .04204 | .01708 | 6.06 |
| connected S0 | .02310 | .00931 | 6.16 |
| shell S1 | .001736 | .0003363 | 26.66 |
| S0/S1 | .29092 | .11672 | 6.21 |

Held raw S0/S1=3.4594, controlled 3.5107, ξ/L diagnostic .24959 and .25218. Original actual active ξ/L certified interval [.24676,.31266]. This supports feasibility of κ=4/3 matching at the current candidate, but neither finite-step discretization nor statistical precision is certified. No physical matched-scale, clock exponent, KL-ratio or Gate D pass. A train/held split, raw values, innovation sums, corrections, coalescence times are preserved in local research archive; the compact independent rows are published in CSV/JSON form.
