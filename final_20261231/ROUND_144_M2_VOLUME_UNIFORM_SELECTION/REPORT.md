# R144 / E–F: volume-uniform observer selection in an interacting rotational lattice

31 December 2026. Analytic result only. **The original critical Gate D remains INCONCLUSIVE / NOT PASSED.** This is a thermodynamic-limit extension of the independently developed M2 selection and constrained-inference results, not the original M1 critical family. No physical acquisitions, confirmation reads, or new formal phase launches.

## Result

Two equal-resource cameras on precisely the same one-mode spatial footprint can remain qualitatively different as the system size tends to infinity: one is exactly reversible at every volume and all movie durations; the other has a strictly volume-independent nonzero lower bound for its two-frame KL at a fixed, nonzero physical delay. At the same time, the true interacting full-state entropy production is extensive. Under the specified model constraints, just the blind camera's time-even autocovariance identifies the total physical dissipation. This rules out a general claim that the thermodynamic limit or loss of an observed arrow necessarily erases direction or dissipation information.

### 1. Actual interacting model, thermodynamic convention

Let a periodic d-dimensional lattice have N sites and fixed lattice spacing; take N to infinity at fixed couplings. In usual extensive-energy coordinates, two real field components per site, both even under time reversal, have

```
H = (κ/2) sum_<ij> |φ_i−φ_j|²
    + sum_i [(r/2)|φ_i|² + (u/4)|φ_i|⁴],
dφ = (−Γ I + g J) ∇H dt + sqrt(2ΓT) dW,
J(φ1,φ2) = (−φ2,φ1), sitewise.
```

Here r,u,Γ,T>0, κ≥0, g≠0, fixed, nearest-neighbor unoriented bonds counted once. This is the B=I, strictly positive bare-mass lattice subclass of M2. It is genuinely interacting for κ,u>0. We do not replace the quartic Gibbs law or dynamics with Gaussian approximations. With fixed spacing, N is proportional to physical volume. In normalized spatial-Haar conventions this is equivalent to rescaling Fourier coordinates by sqrt(N); the noise and Hamiltonian must be rescaled together.

Gibbs μ∝exp(−H/T) is the actual stationary law: J is constant skew, div(J∇H)=0, and (J∇H)·∇H=0. Quartic confinement and nondegenerate diffusion give finite-volume uniqueness. The real Hessian satisfies ∇²H≥r I, hence the Gibbs logarithmic Sobolev and Poincaré inequalities hold with Gaussian variance proxy T/r. The dissipative generator has energy Dirichlet form ΓT E|∇f|² and the skew part drops from the norm derivative, so stationary centered ||P_t f||₂≤exp(−Γrt)||f||₂ at the actual physical time t. No uniform critical clock or lattice-to-continuum limit is claimed.

### 2. Real full-state entropy production is extensive

In the all-even, fixed-drive convention, j=gJ∇H and

    Sdot_N = g²/(ΓT) E|∇H|² = (g²/Γ) E tr ∇²H.

The second equality is Gibbs integration by parts, not a fluctuation approximation. A periodic nearest-neighbor lattice has Laplacian operator norm ≤4d and diagonal 2d (for sufficiently large side lengths). The quartic two-component Laplacian is 4u|φ_i|². By internal reflection the point means vanish, and the component variance bounds give E|φ_i|²≤2T/r. Consequently

    (2r g²/Γ) N ≤ Sdot_N ≤ (g²/Γ)[2(r+2dκ)+8uT/r] N.

Both bounds are independent of N, with strictly positive lower constant. It follows that Sdot_N=Θ(N).

### 3. Matching noisy cameras on arbitrary normalized low modes

Choose any real unit spatial vector w (sum_i w_i²=1), including a real normalized lowest-wavenumber Fourier mode in each increasing box. Set U=w·φ1 and V=w·φ2. Each has zero mean and the same true static law. The directional Hessian bound is

    r ≤ E H_UU = E H_VV ≤ K_* = r+4dκ+4uT/r,

because the quartic directional Hessian at site i is u(|φ_i|²+2φ1i²) and Eφ1i²=Eφ2i²≤T/r. The exact Gibbs identities E[U H_U]=T and E H_U²=T E H_UU, together with Cauchy, imply

    T/K_* ≤ Var(U)=Var(V) ≤ T/r.

Thus normalized low-mode signal scales are controlled on both sides at all volumes, not assumed Gaussian.

At every sample let independent Gaussian noises Z1, Z2 have fixed variances σ1²,σ2²>0. Compare

    C+ : (U+Z1, λ V+Z2),
    C0 : (U+Z1, λ U+Z2),

with 0<λ≤1. The two use the same two sensor channels, spatial w, gains, per-channel noise, frame budget and marginal per-channel SNR. C0 is allowed a duplicate spatial field sample with independent sensor noise; no independent-signal advantage is silently assigned to it. The vector-valued camera has a different internal orientation, not a different resource. Static calibration SNR remains volume-uniform (for each fixed λ) by the bounds above.

Internal reflection flips φ2, maps L to its Gibbs adjoint, and preserves the Gibbs law. With unchanged noise this gives equality of forward and reversed C0 history laws for *every* time grid and N. Therefore I(C0)=0 exactly, even though Sdot_N≥cN.

### 4. Fixed physical delay, volume-uniform strict KL for C+

Define F_w(t)=E[U_0 V_t−V_0 U_t]. Its true derivative at zero is F_w'(0)=2gT by Gibbs IBP. Write L=S+A, with S self-adjoint and A skew in μ. Differentiating each correlation a second time gives terms <L*U,P_t LV> and <L*V,P_t LU>. For this J and symmetry,

    ||LU||²=||L*U||²=||LV||²=||L*V||²
              =(Γ²+g²)T E H_UU ≤ M_*=(Γ²+g²)T K_*.

The mixed derivative-product moment vanishes by Gibbs internal reflection. The Markov contraction in L² now implies |F_w''(t)|≤2M_* for all t≥0. All terms belong to the relevant generator domains because the observables are finite-dimensional linear functions and all required polynomial Gibbs moments exist. Hence

    |F_w(h)−2gTh|≤M_* h²,
    |F_w(h)|≥|g|Th  for 0<h≤|g|T/M_*.

The same positive h can be chosen at all volumes and all w. It is a fixed physical delay, not an engineering step growing with N.

For a two-frame C+ movie set W=Y1(0)Y2(h)−Y2(0)Y1(h). The forward mean is λF_w(h), the reversed mean its negative. Noise independence and zero means give exactly this expectation. Gibbs Herbst bounds and sensor noise give sub-Gaussian variance proxies s1²=T/r+σ1² and s2²=λ² T/r+σ2²; each fourth moment is ≤16 s_j^4 (integrate the two-sided tail). Cauchy and (a−b)²≤2a²+2b² yield

    E_P W²=E_Q W² ≤ 64 s1² s2²,

where Q is the reversed movie law, and equality of second moments uses W's antisymmetry. For any densities p,q, the Hellinger square H²=∫(√p−√q)²≤KL(p||q); Cauchy shows

    (E_P W−E_Q W)²≤2(E_P W²+E_Q W²) H².

Combining gives the exact finite-volume lower bound, valid uniformly in N,

    I(C+) ≥ λ² g² T² h²/(64 s1² s2²) >0.

No short-time limiting interchange is used. A two-frame marginal lower bound also holds for any longer symmetric grid containing that lag as a reversal-symmetric subgrid. The result covers a real infrared Fourier mode w_N with k_N→0, so it contrasts with the vanishing scalar M1 noisy IR KL in the independently proved noncritical window. It does not assert a limit of I(C+) exists or that one model proves M1 criticality.

An upper bound for the two-frame C+ law follows via the exact reflection coupling of the forward and reversed latent history: the even entries coincide, the odd entries change sign. Conditional Gaussian KL is 2λ²/σ2² times the sum of the two V². Joint convexity / data processing thus yields

    I(C+) ≤ 4λ² T/(r σ2²).

For fixed h in the guaranteed window, these inequalities give I(C+)=Θ(λ²) as λ→0 with constants uniform in *all* volumes; no Gaussianization/weak-sensor limit exchange. For general fixed λ the lower is still strict. The absolute lower bound is conservative; it does not estimate the actual KL.

For equal-prior error ≤0.2 on n independent short movies, TV≥0.6 is necessary. Pinsker and the upper KL require n≥0.72 rσ2²/(4λ² T). The sample-mean sign test of W (sign calibrated by known g) attains error ≤0.2 for n≥5·64s1²s2²/(λ² g² T²h²), via Chebyshev in each direction. Hence independent-movie detection cost Θ(λ⁻²) uniformly over thermodynamic volume, while the blind camera cannot beat random guessing regardless of the number of movies. This counts independent records, not raw physical integration time.

### 5. Dissipation identifiable even with exact reversible history

Assume H,T,Γ fixed known and g is the only unknown drive parameter. The single even observable covariance C_U(t) satisfies

    C_U''(0+) = ||S U||²−||A U||²
               = (Γ²−g²)T E H_UU.

The known positive E H_UU≥r gives

    g² = Γ²−C_U''(0+)/(T E H_UU).

Thus the whole exactly reversible C0 path law, with calibrated independent sensor noise, determines g² and the full Sdot_N for every volume; the two possible signs ±g remain indistinguishable but have identical entropy rate. At nonzero lag the noisy covariance equals the latent one; at zero lag subtract the known noise variance. The conditioning of this algebraic inversion to curvature error is bounded by 1/(Tr) independent of N. This is a model-class identifiability theorem, not a universal lower EPR inferred from an arbitrary reversible movie, nor a claim of noise-free finite-sample differentiation.

### 6. Scope, conservative explicit example and novelty

For d=3, Γ=T=r=u=1, κ=1/2, g=1/5, σ1=σ2=2/5, λ=1/10, h=1/100:
K_*=11, M_*=286/25, h≤5/286. Exact constants yield 0.08N≤Sdot_N≤0.64N. The C+ guaranteed lower is greater than 3.16×10⁻⁹ nat for every N; I(C0)=0. The conservative C+ upper is 0.25 nat. These are theorem bounds, not numerical measurements. For any fixed h in the allowed range, the qualitative separation holds as N→∞, with λ arbitrary but fixed nonzero.

The original finite-grid E theorem already derived Fisher selection and weak sensor asymptotics; this proof adds uniform finite physical time inequalities and weak-sensor cost, actual interacting extensive EPR, low-wave thermodynamic sequence, and volume-uniform curvature conditioning. Time-even EPR inference is known, so retain the specific compatible-class equality, not a priority claim. The physical comparison is two *different* noncritical model families M1 and M2, not two critical exponents in one fixed point. Original D, Phase04/05 confirmation, Q, and formal headline G remain unpassed/deferred as recorded in the gate ledger.
