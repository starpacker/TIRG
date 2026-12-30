# ROUND 63 — 原真临界易感必须选择低局域势的随机灵敏度：实际 semigroup Bochner 约束

2026-12-31 07:36–07:48 Shanghai (with continuation across scheduled wakes). Gate D OPEN. No integration, no confirmation, original zero-field fixed drive. R56–60 actual original finite-burn data are consistent with positive mass and limited feedback, not a continuum no-go theorem. Need attack actual population criticality, not just prepare more static fits. Here obtain a necessary *actual stationary semigroup* condition different from R20's random prescribed-complement Schur work. It directly includes physical noise smoothing in state space.

## 1. Exact pointwise common metric, retain substantially more quartic

Physical b(X)=−9K X−τX−P X³/18+a P|DX|², K=−Δ with spectrum in [0,1], a=.18√3 (a²=.0972), diffusion 1/V. Let G_s=I−sK, s∈(0,1/4). Repeat the **actual full Galerkin** adjoint calculation of [826822c](https://github.com/starpacker/TIRG/commit/826822c): for a real v, P_v=||Xv||² and Q_v=||v DX||²,
<G_s v,Db(X)^*v>
=−<G_s v,(9K+τ)v>−P_v/6+s||D(Xv)||²/6−s Q_v/6+2a<v DX,D G_s v>.
The sharp Fourier cutoff supports Xv in radius2; Bernstein ||D(Xv)||²≤4P_v, exact integration by parts. Completing the active square against −s Q_v/6 gives
<G_s v,Db^*v>≤−<G_s v,[τ+(9−6a²/s)K+6a² K²]v>−(1−4s)P_v/6.

For the present all-mode test instead of s=.24 high contraction take **s=6a²/9=.0648**, so 9−6a²/s=0, G_s≥.9352 I, 6a²=.5832, γ=(1−4s)/6=.123466666666…:
\[
\langle G_s v,Db^*v\rangle\le -\tau\|v\|_{G_s}^2-.5832\|K G_s^{1/2}v\|^2-\gamma\|Xv\|^2.
\]
This holds **pointwise for every actual X**, with no clamped/reference density, regardless of low mode configurations, and retains 74.08% of the original Euclidean quartic damping (instead of 4%). No choice of physical K or bare τ changed.

## 2. Actual semigroup identity with genuine state-space Hessian

Let P_t be the actual stationary full diffusion semigroup at finite R, f(X)=q=e_0·X. u_t(X)=∇_X P_t f(X) is the actual gradient **conditioned on current full state**, not an arbitrary path tangent. The differentiation identity is
∂_t u=L u+Db^*u.
Use stationarity and the constant metric G_s (not assuming reversibility):
½ d/dt E||u_t||_{G_s}²
=−V^-1 E||∇_X u_t||_{G_s,HS}² + E<G_s u_t,Db^*u_t>.
Finite cutoff elliptic smoothing, polynomial Lyapunov bounds, common metric tangent control on finite times and localized integration by parts justify the identity first for cutoffs then limits. The variance dissipation identity is independently exact:
χ_q=V Var(q)=V Var(P_T q)+2∫_0^T E||u_t||²dt.
At finite R ergodicity gives H_0=∫_0^∞ E||u_t||²dt=χ_q/2; no assumption about the physical mixing exponent is used. Let
B=∫ E||u_t||_{G_s}²dt≤H_0,
D=V^-1 ∫ E||∇_X u_t||_{G_s,HS}²dt,
H=∫ E||X u_t||²dt,
K_2=∫ E||K G_s^1/2 u_t||²dt.
Integrating the pointwise bound and discarding nonnegative terminal energy yields
**D+γ H+.5832 K_2≤1/2+|τ|B** for −.234≤τ≤0.
All terms actual apart from explicit algebraic metric; no average-vs-inversion of path operator. Infinite integrals justified by nonnegative monotone limits, D,H,K2 finite via this bound.

Interpret a true sensitivity-weighted law Π_R on X and spatial x, with density H_0^-1 ∫_0^∞ |u_t(X,x)|²dt relative to μ_R×normalized torus. Then
\[
\gamma E_{\Pi_R} X(x)^2+D/H_0+.5832 K_2/H_0\le |\tau|+1/\chi_q.
\]
This is an actual Markov semigroup energy restriction: if there is critical divergence, its real sensitivity must reside in low local field-amplitude configurations, or pay state-space Hessian and spatial curvature at the same budget. It is not a tangent sampled independently of field.

## 3. Strict required selection for genuine regular slow candidate

Use the previous true **unweighted regular-slow candidate** moment caps as in ROUND12/20 (not assumed for any arbitrary mass family): z=E∫X², Λ=τ+z/6≥.098+o(1), z≤7.71+o(1), Q=E∫X⁴≤59.38+o(1). For such a genuinely critical sequence, χ_q→∞. At any τ∈[−.234,0],
z−|τ|/γ ≥ .588−6(.234)·4s/(1−4s)+o(1) = .0967516198704…+o(1).
Hence
**z−E_{Π_R} X² ≥ .0967516+ (D+.5832K_2)/(γ H_0) −o(1).**
Without even paying actual Hessian or spatial curvature, criticality requires a strictly nonvanishing negative correlation between the squared local field and the true semigroup squared sensitivity. In integrated form,
−∫_0^∞ ∫ Cov_μ(X(x)²,|u_t(X,x)|²) dxdt ≥ (.09675−o(1)) χ_q/2.
Translation symmetry identifies E X(x)²=z at each point. Cannot declare critical absent from unconditional positive restoring or finite moment caps alone: the missing mechanism is precisely this real selected population, not a generic unspecified stochastic operator.

## 4. Quantitative hidden-state fraction of uniform field response

For the same q invariant under translations, the deterministic mean of gradient u_t lies solely in the uniform Fourier coordinate: E u_t=r_t e_0, where r_t=E∂_q P_t q is the exact instantaneous linear uniform-drift response kernel with original steady initial state (integral yields step field response). Define v_t=u_t−r_t e_0, F=∫ E||v_t||²/H_0 ∈[0,1], so H_0=∫r_t²+∫ E||v_t||². No equilibrium FDT assumed.

Expanding the quartic term gives
H ≥ z (1−F)H_0 − 2 sqrt(Q−z²) sqrt[F(1−F)] H_0,
where the positive X²v² term is discarded and the cross term uses E v_t=0, translation symmetry, Cauchy over state, space and time. Combining with §3,
zF+2 sqrt(Q−z²) sqrt[F(1−F)] ≥ .0967516−o(1) + (D+.5832K_2)/(γ H_0).
At F≤.000038, conservative 7.71F+2sqrt(59.38F)≤.095297<.0967516. Thus a true regular critical sequence must satisfy
**liminf F > .000038** (nonzero hidden-state-dependent semigroup sensitivity fraction), equivalently limsup [2∫r_t²/χ_q] < .999962.
This small rigorous floor rules out deterministic state-independent linear gradient dynamics for the true critical limit in the window; it does not establish the fraction of actual entropy production or camera information. Using actual selected state-space Hessian or spatial gradients would strengthen it. It clarifies why finite observed nearly linear positive-mass response (R57/R59) cannot be silently assumed to persist to a critical point.

## 5. Exact remaining condition and Gate status

New direct population no-go if the true gradient-weighted field depression can be bounded strictly below .09675 (or if the normalized gradient deterministic fraction tends to1) under the regular candidate. To pay it one needs actual stationary gradient law or a uniform conditional concentration/Schur fluctuation theorem, not just more linear auxiliary controls. R56–60 only finite-box time-even diagnostics, not rigorous evidence for such a bound as R→∞. This deliberately does not replace open first gate with a theorem assuming its answer.

Gate1 INCONCLUSIVE, Gate2 actual R3 same-box conditional IA<IB plus R62 phase/noise robustness but no proven critical family, Gate3 true z, θ_A/B, actual J²/Jp and singular EPR unproved. No physical integrations, confirmation sealed, no Phase04.
