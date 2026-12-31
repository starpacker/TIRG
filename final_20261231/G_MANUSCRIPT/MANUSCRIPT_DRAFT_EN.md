# Dissipation without an observable arrow: spatial Gaussianization and measurement selection in interacting stochastic fields

**Research draft — 31 December 2026.** Prepared for the project lead's scientific review; author attribution and journal choice are not finalized. This is a bounded alternative to the original critical-scaling TIRG manuscript. It does **not** claim that the original critical Gate D passed, that two different finite critical detection exponents were measured, or that a journal has accepted the work.

## Abstract

Dissipation, the statistical ability to distinguish time-reversed records, and the inference of dissipation from such records are different physical questions. We establish a quantitative separation in a three-dimensional interacting driven scalar field with a fixed physical ultraviolet cutoff. Over an explicit noncritical mass interval, the actual steady-state entropy production is proportional to volume, whereas the reversal relative entropy of noisy low-frequency movies is bounded by a positive power of the fraction of resolved Fourier modes, even for a sufficient polynomially growing camera dimension or spatially localized mesoscopic averages, and without increasing the physical sampling interval with volume. The proof uses a volume-uniform logarithmic Sobolev estimate, the concentration of the brackets of true transition martingales and Gaussian measurement smoothing, rather than replacing the hidden dynamics by a Gaussian process. In a complementary interacting rotational two-component field, we derive an exact selection rule for the leading short-window reversal information: it is governed by the antisymmetric dynamical pairing restricted to the measured subspace, weighted by the Fisher information of its noisy stationary distribution. A reflection-invariant camera is exactly blind for every duration, while an equal-resource symmetry-breaking camera recovers information at quadratic weak-sensor order; in a contracting interacting lattice subclass both the Gaussian approximation of the true infrared movie and its nonzero direction information are uniform in thermodynamic volume. Thus Gaussianization itself does not force reversibility. Under specified model constraints, the total dissipation remains uniquely inferable from time-even autocovariance curvature in the completely reversible observed history, with a volume-uniform finite-record upper bound for estimating its density. These results distinguish the loss of an observable arrow from the loss of thermodynamic identifiability.

## 1. Introduction

Steady-state dissipation measures time-reversal breaking of a physical stochastic process, but an observer rarely has its entire spacetime record. In active fields, entropy-production spectra and fluctuation–response violations expose irreversibility beyond apparent equilibrium behavior [1,2]. Information itself can be lost through both spatial and temporal coarse graining [3,4]. In particular, a physically dissipative process need not retain a readily detectable arrow in its measured coordinates. This broad phenomenon is established; the question here is to obtain quantitative statements for true interacting fields and fixed measurement resources, including the possibility that an exactly reversible observed law nevertheless constrains the hidden thermodynamics.

The distinction matters near criticality. Caballero and Cates [1] related singular entropy production to the correlation volume of active fields. This does not by itself determine the relative entropy of the marginal distribution of a finite-resolution movie; nor does a small observed value imply a new critical exponent. An apparent decrease caused by the growth of the physical frame interval must be separated from actual spatial information loss.

We study three related statements: spatial Gaussianization of the infrared fluctuations at fixed physical driving; the geometric selection rule of noisy cameras; and the model-constrained inference problem when the observed arrow is zero. The principal scalar-field theorem is in a **noncritical** mass window, not a proof of critical universality. The two-component model gives exact finite-grid selection and recovery results, including a volume-uniform fixed-lag extension on its positive-mass lattice subclass. A separately preselected adaptive nonreciprocal Ising model provides a finite local protocol check, not a critical exponent replication.

## 2. Physical definitions and protocols

Write the stationary full-path probability as `P`, and time reversal (all variables even, drive held fixed) as `P^rev`. For a time-reversal-compatible measurement channel `C`, with the same noise in the two directions, define

$$
I_C = D_{\mathrm{KL}}(C_*P\Vert C_*P^{\rm rev}).
$$

For a stationary nondegenerate diffusion of diffusion matrix $DI$, density $\rho$ and drift $b$, its steady current velocity is $j=b-D\nabla\log\rho$ and the physical all-even full-path entropy production rate is

$$
\dot{\mathcal S}=D^{-1}\mathbb E_\rho\|j\|^2.
$$

Then $D_{\mathrm{KL}}(P_{[0,T_w]}\Vert P_{[0,T_w]}^{\rm rev})=T_w\dot{\mathcal S}$ and data processing gives $I_C\le T_w\dot{\mathcal S}$. Data processing does not specify either the decay of $I_C$ under changing spatial resolution or whether a particular zero-arrow record is informative about a restricted dynamical model.

We use independent Gaussian noise at each sampled time, the same fixed finite number of channels and frames, and center signals by their common stationary means. In the scalar model, the noise is calibrated to a fixed fraction of the passive reference standard deviation at the same scale. Physical time, as opposed to the engineering time used to implement a simulation, is explicitly retained.

## 3. Spatial information loss in a genuine noncritical active scalar field

### Model and theorem

The physical domain is a periodic cube of length $2\pi R$, with normalized spatial Haar measure and $V=R^3$ (a proportional volume convention). Let $P_R$ retain the real Fourier modes of physical wavenumber $|k|\le1$, and $K=-\Delta$. The nonconserved dynamics are

$$
 dX=\left[(-9K+\beta)X-P_RX^3/18+aP_R|\nabla X|^2\right]dt+\sqrt{2/V}\,dW,
 \qquad a=0.18\sqrt{3}.
$$

The external field is zero and $\beta=-\tau\ge0$ is the negative-mass magnitude. The drive, physical cutoff and thermal noise are fixed. The unique finite-volume stationary law is not assumed to be Gibbs.

**Theorem 1 (noncritical separation, with quantitative certificates).** For the sufficiently large boxes covered by the explicit technical bounds ($R\ge10^6$), in $0\le\beta\le1/800$, the stationary logarithmic Sobolev constant in the convention $\operatorname{Ent}_\mu f\le CD\mathbb E_\mu(|\partial f|^2/f)$ is smaller than 1000, with $D=1/V$. True centered linear Fourier variances obey $V\operatorname{Var}_\mu(X_k)<2000$ and the centered physical semigroup norm decays at rate at least $1/2000$. In this window the true normalized two-point infrared spectrum is flat on every band whose physical wavenumber tends to zero; it does not have the nontrivial fixed-size-ratio critical shape.

For any fixed finite number of noisy linear channels and a finite symmetric time grid (with a growing-dimension extension below), let $m_R$ be the number of real retained modes in the union of their spatial supports, with $m_R/V\to0$. Bounded normalized readout gains follow in particular from the passive-reference noise calibration. There are constants $A,\eta>0$, independent of $R$ in the window, such that

$$
 I_C(R)\le A(m_R/V)^\eta.
$$

The bound holds also at a correctly matched finite physical frame interval; it is not merely a consequence of slowing the camera. On the same true noncritical family, for all $R\ge10^6$ under the common explicit volume bound,

$$
2.4\times10^{-9}V<\dot{\mathcal S}_R<130.3452V.
$$

Thus, for a fixed nondegenerate-duration movie, the fraction of full path reversal information retained by the measurement is at most $O(V^{-1}(m_R/V)^\eta)$. In particular, a fixed six-real-mode readout has a genuine vanishing upper bound despite extensive full-state dissipation.

The interval end and box length are sufficient analytic bounds, not estimates of a transition. The proof does not cover deeper fixed negative masses; neither the small-window result nor the information exponent $\eta$ is a critical exponent.

### Proof idea

The explicit logarithmic Sobolev estimate uses actual entropy-tilted trajectories and a common quadratic metric for the nonlinear drift. Local thermal noise prevents near-optimal entropy directions from concentrating indefinitely on anomalously weak damping regions. A delayed marking construction transports the four-moment cost to a longer time interval while retaining the original cutoff and noise. The quantitative contradiction is checked by directed rational arithmetic. The corresponding derivative estimates give a fourth trace bound for the Hessian of a true transition expectation, proportional to the number of source modes. Its consequence is a quantitative concentration of the quadratic variation of the true transition martingale.

Each finite-dimensional projection of the low-frequency movie can be decomposed into a transition martingale and an exponentially small remote-history remainder. Brownian time change couples the martingale to a Gaussian with the same variance; the bracket fluctuation is at most a positive power of $m_R/V$. Separately, spatial translations and inversion force the actual finite-volume two-time Fourier covariance matrices to be time-reversal symmetric. Thus the Gaussian comparator with the **actual** covariance is reversible, without assuming the actual process is Gaussian. Fourier smoothing by the fixed measurement noise yields a uniform observed-density approximation. The stationary logarithmic Sobolev bound provides tails and a common positive density envelope, upgrading this to relative entropy. This gives the measurement bound from the real nonlinear dynamics without taking the weak-Gaussian limit as an entropy assertion.

The extensive entropy production follows from a solenoidal curl test and a true Fisher trace identity. Its lower bound is positive uniformly for sufficiently large volume throughout $0\le\beta\le.234$, independently of the small-window estimate. An upper bound follows from the orthogonality of stationary currents to gradients, the field's band limit and its true fourth-moment bound. A detailed proof map and compact derivations, including the common explicit finite-volume EPR threshold, are provided in Supplement S1–S3. The underlying explicit-window proof and all constant checks are recorded at immutable source refs; the independent replay does not replace full mathematical peer review.

**Sampling-time effect.** If instead an engineering frame interval is held constant so that the physical interval grows as $\Delta=.004(R/3)^2$, entropy contraction of the true filtering posteriors gives a stronger movie upper bound $I_C\le A(1+\Delta)e^{-\Delta/C}$. For a single arbitrarily long but equally sparse record, the required number of observed frames to reach a fixed direction error is at least exponential in $\Delta$. This second effect is distinguished from the spatial bound in Theorem 1.

### Polynomially growing spatial measurements

The fixed-dimension restriction can be relaxed without taking a high-dimensional joint limit on faith. Let $d_R$ be the total number of scalar noisy movie entries, keep the physical frame count fixed, and require the whitened spatial row operator (after extracting the $\sqrt V$ normalization) to have bounded operator norm. For $\delta=m_R/V$, a multivariate transition-martingale argument gives, for some $a,C>0$ independent of dimension,

$$
 \operatorname{TV}(P_R,G_R)\le C d_R\delta^a,
$$

where $G_R$ is the reversible Gaussian with the **actual observed** covariance. The proof compares the true vector martingale with a deterministic covariance heat evolution while preserving the physical Gaussian channel: the smoothed bounded test has Hessian Frobenius norm at most $\sqrt2$ independent of dimension. Pairwise bracket concentration then bounds the martingale error by its matrix Frobenius fluctuation. Remote-history and true covariance corrections preserve the positive power. Uniform directional actual stationary tails and the Jensen density envelope yield

$$
 I_C\le C' d_R\delta^a[d_R+1+\log(1/\delta)]
$$

when the TV upper is sufficiently small. In particular $d_R\le\delta^{-a/4}$ implies $I_C\le A\delta^{a/2}$. A sufficiently small fixed power-law number of individual low-frequency Fourier modes, $m_R\asymp V^s$ with $0<s<a/(4+a)$, can therefore be measured at identical fixed physical times and calibrated noise while the entire noisy arrow still vanishes. This concerns the noncritical certified window only; there is no dimension-unrestricted continuum observation, arbitrary adaptive sensing, or critical exponent claim.

### Localized mesoscopic readout

The estimate is not confined to global Fourier components. For a row $\phi$ of bounded normalized spatial norm and Fourier coefficients $c_k$, the actual fourth-trace argument depends on the effective Fourier participation $b(\phi)=\max[1,(\sum_k|c_k|)^2]$: by translation covariance of each single-mode gradient and Minkowski, its pointwise gradient second moment is bounded by $Cb(\phi)e^{2\beta t}$, while its integrated second moment is bounded by $Ce^{2\beta t}$. The fourth-trace Gronwall source is therefore $b(\phi)e^{Ct}$, with a time-independent coefficient multiplying the trace itself. The growing-dimension theorem holds with $\delta=\max_i b(\phi_i)/V$.

For a smooth local spatial average of physical radius $\ell_R\to\infty$, $\ell_R/R\to0$, normalized in spatial Haar norm, Fourier decay gives $b(\phi)/V\le C\ell_R^{-3}$. Projecting the measurement onto the *original* sharp physical sphere preserves this bound and its normalization up to a bounded factor. Each fixed-noise passive reference is controlled uniformly. Several disjoint-window measurements before projection obey the required spatial operator norm bound afterwards; they are not assumed independent. For the same fixed physical clock and sufficiently small polynomial measurement dimension $d_R\le c\ell_R^{3a/4}$, the true noisy movie obeys

$$
 I_C\le A\ell_R^{-3a/2}.
$$

The number of disjoint windows also obeys the geometrical packing limit in the periodic box. Thus the loss concerns the actual spatial averaging length, not only volume-global Fourier modes or a stretched clock. It does not apply to a camera of fixed microscopic resolution, and the sufficient power is not a critical exponent.

### A finite-volume observation benchmark

An independently archived, much smaller reference box uses the original R3 continuous active steady-state protocol at $h=.004$ in engineering units: the predefined cameras each read three complex Fourier modes with matched wavevector magnitudes and Gaussian noise. Under the historical moment, density, numerical and statistical certificates, directed outward bounds give

$$
 I_A\le50.166842\;\mu\mathrm{nat}<50.730700\;\mu\mathrm{nat}\le I_B.
$$

For the equal-prior target error $0.2$, any classifier for A with 28,230 independent movies remains above this error, while an explicit B witness achieves it with 28,200 movies. Thus $N_B\le28200<28231\le N_A$. In the small-error limit the independent-movie Chernoff cost of B is strictly smaller (asymptotic ratio below 0.988895). This is separate finite-box evidence of observable selection, **not** an evaluation of the asymptotic small-negative-mass window, an extrapolation of the rate $\eta$, or a true critical double-exponent result. The five-frame, fixed-noise short-window coefficients at R3 are independently strictly ordered as well. Full archive provenance and old numerical-risk conditions must accompany these claims.

## 4. Exact noisy-camera selection in an interacting rotational field

Consider the finite lattice dynamics

$$
 d\Phi=[-\Gamma\nabla H+gK_r\nabla H]dt+\sqrt{2\Gamma T_b}\,dW,
 \qquad
 K_r=J\otimes B,\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad B=B^\top.
$$

The quartic interaction $H$ is invariant under internal O(2) rotations and reflection $\mathcal R:(\phi_1,\phi_2)\mapsto(\phi_1,-\phi_2)$. The Gibbs law $\rho\propto e^{-H/T_b}$ is stationary even at nonzero $g$: $K_r$ is skew, its work on $\nabla H$ vanishes, and its divergence with this density is zero. The physical current is $j=gK_r\nabla H$. For fixed $g$, the physical time reversal is the adjoint process, equivalently the reflection of the original full path. Hence an arbitrary reflection-invariant observation of even coordinates over any history has **exactly zero** reversal relative entropy, despite positive full-state EPR.

**Theorem 2 (noisy finite-dimensional selection).** Let $C$ be any real linear observation, with fixed positive definite per-frame Gaussian covariance $\Sigma$, and a symmetric grid $ht_l$ of $n$ frames. Set $c_l=t_l-\bar t$. Let $Y=C\Phi+Z$, $Z\sim N(0,\Sigma/n)$, be the static averaged noisy readout, and $F_C=\mathbb E[\nabla\log p_Y(\nabla\log p_Y)^T]$ its static location Fisher matrix. Then

$$
 \lim_{h\downarrow0}\frac{I_C(h)}{h^2}
 =2\Big(\sum_lc_l^2\Big)g^2T_b^2\,
 \operatorname{tr}[\Sigma^{-1}\Omega_C F_C\Omega_C^T],
 \qquad \Omega_C=CK_r C^T.
$$

For nonzero drive and a nondegenerate temporal grid this coefficient is positive exactly when $\Omega_C\ne0$. The equality follows from the exact first derivative of the true noisy multitime path density and from Gibbs integration by parts, which yields $\mathbb E[Cj\mid Y]=-gT_b\Omega_C\nabla\log p_Y$. The Fisher matrix satisfies $\operatorname{Cov}(Y)^{-1}\preceq F_C\preceq n\Sigma^{-1}$, giving quantitative bounds without a Gaussian assumption on the field.

This is a leading short-window selection rule, not an all-duration no-go whenever $\Omega_C=0$; the latter additionally requires the exact reflection symmetry.

### Same-resource recovery

For spatial test $w$ with $w^TBw\ne0$, set $U=w\cdot\phi_1,V=w\cdot\phi_2$. The two cameras $(U+Z_1,\lambda V+Z_2)$ and $(U+Z_1,\lambda U+Z_2)$ have the same spatial footprint, sensor number, gain and per-channel signal-to-noise ratio, because the true Gibbs law has internal O(2) symmetry. The second camera is blind for any history; the first has a strictly positive leading short-window coefficient of order $\lambda^2$.

There is also a true fixed finite-lag result. For any finite grid, write even observed history as $Y_e$ and odd latent history as $V_{\rm hist}$. The reflection maps the forward odd history to its negative, keeping the even law fixed. For fixed positive Gaussian odd-noise covariance $\Sigma_v$,

$$
 \lim_{\lambda\to0}I(Y_e,\lambda V_{\rm hist}+Z_v)/\lambda^2
 =2\mathbb E\|\mathbb E[V_{\rm hist}\mid Y_e]\|^2_{\Sigma_v^{-1}}.
$$

If $Bw=\kappa w$ with $\kappa\ne0$, the cross-time witness $F(t)=\mathbb E[U_0 V_t-V_0 U_t]$ has $F'(0)=2gT_b\kappa$ and $|F(h)-2gT_b\kappa h|\le M h^2$ for known finite $M$. Thus a specified positive finite delay is visible; the witness is unaffected in mean by independent readout noise. For these fixed physical delays the optimal independent-record detection count at a fixed error threshold has matching lower and achievable upper scaling $\Theta(\lambda^{-2})$. The order of limits matters; this is not a statement about a thermodynamic critical exponent.

### Uniform selection at thermodynamic volume

The recovery can be strengthened in a genuine interacting nearest-neighbor lattice subclass with fixed positive mass $r>0$, fixed quartic and gradient couplings, fixed bath and drive, and $B=I$. Use extensive-energy coordinates at fixed lattice spacing and a spatial unit vector $w_N$ (for example, the real lowest Fourier mode as the box grows). Let $N$ denote the number of sites. In this model the entropy rate obeys

$$
\frac{2rg^2}{\Gamma}N\le\dot{\mathcal S}_N\le
\frac{g^2}{\Gamma}[2(r+2d\kappa)+8uT_b/r]N.
$$

For the even and symmetry-breaking cameras above, define $K_*=r+4d\kappa+4uT_b/r$, $M_*=(\Gamma^2+g^2)T_b K_*$, and $s_1^2=T_b/r+\sigma_1^2, s_2^2=\lambda^2 T_b/r+\sigma_2^2$. At every $N$, for an identical fixed physical two-frame delay $0<h\le |g|T_b/M_*$,

$$
 I_{C_0}=0,\qquad
 \frac{\lambda^2g^2T_b^2h^2}{64s_1^2s_2^2}
 \le I_{C_+}\le\frac{4\lambda^2T_b}{r\sigma_2^2}.
$$

Here the two positive noise variances are per-channel, and $0<\lambda\le1$. The variance of the actual normalized signal lies between $T_b/K_*$ and $T_b/r$. Thus the same-footprint, same-SNR distinction survives as $N\to\infty$, uniformly in volume, even for a spatial mode tending to zero wavenumber. At the same fixed delay the independent-movie detection cost of the visible camera is $\Theta(\lambda^{-2})$ uniformly in volume. The proof uses strong Gibbs convexity, the actual generator cross-time witness and Hellinger comparison, not a Gaussian latent limit. This gives a contrasting noncritical example to scalar M1: increasing volume or approaching zero physical wavenumber is not itself sufficient for arrow blindness. A Gaussian movie comparison for M2 is established below under the additional contraction condition $|g|\le\Gamma$. It does not demonstrate two critical exponents of a common model.


### Gaussian infrared movies can still have an arrow

There is a controlled contrast between the two interacting fields, beyond the finite-volume witness. In the preceding positive-mass rotational lattice take $0<|g|\le\Gamma$, fixed spatial spacing, and a fixed number of normalized Fourier rows whose largest site weights are $O(N^{-1/2})$. At fixed physical times, the latent movie has a quantitative multivariate Gaussian approximation in characteristic functions with the **actual** covariance $S_N$:

$$
\left|\mathbb E e^{i\omega^T Z_N}-e^{-\omega^T S_N\omega/2}\right|
 \le C(|\omega|+|\omega|^2+|\omega|^3)N^{-\delta}
$$

for some $\delta>0$. With fixed positive Gaussian sensor noise, the true noisy reversal information differs from the reversal KL of the actual-covariance Gaussian by $O(N^{-\eta})$, $\eta>0$. This approximation does not require convergence of the covariance sequence. The Gaussian KL equals $\tfrac12[\operatorname{tr}(\Sigma_{\rm rev}^{-1}\Sigma)-d_{\rm movie}]$ for the noisy movie covariance $\Sigma$ and its time-reversed permutation $\Sigma_{\rm rev}$.

The proof couples the interacting stationary process to a zero-initialized process using pathwise contraction, and then couples each site to an auxiliary local trajectory depending only on a radius-$O(\log N)$ Brownian-driver neighborhood. A path-counting bound controls the actual local truncation; separated blocks then give a Gaussian characteristic-function estimate. Uniform moment and Gaussian smoothing bounds control the full observed KL. No independent-site or Gaussian latent model is assumed.

For the symmetry-breaking camera at the common finite physical delay the actual antisymmetric lag-covariance difference stays nonzero, so the Gaussian comparator is irreversible and the true KL remains uniformly positive. The reflection-blind camera is exactly reversible. In M1, by contrast, translation and inversion symmetry make its actual scalar Fourier covariance reversible; there the Gaussianization removes the arrow quantitatively. Thus Gaussian infrared statistics alone do not dictate observable reversibility: the time-reversal symmetry of the dynamical covariance matters. This comparison uses two distinct noncritical model classes and does not imply the two originally proposed critical exponents.

The comparison also applies to localized mesoscopic averaging windows of radius $\ell\to\infty$ with $\ell$ small compared with the box side. The same-noise coupling in this rotational subclass contracts the extensive fourth norm as well as the second norm: each spatial bond obeys $|(F(x)-F(y))\cdot J(x-y)|\le(F(x)-F(y))\cdot(x-y)$ for $F(x)=|x|^2x$, by the segment derivative, and $|g|\le\Gamma$. Translation invariance then gives uniform pointwise second/fourth-moment coupling estimates. The local-driver block proof can therefore use the averaging volume $\ell^d$ rather than the total box volume, even if the former grows very slowly. A fixed count of normalized, localized rows with maximum site weight $O(\ell^{-d/2})$ has the same positive-power actual-covariance Gaussian comparison, with error now $O(\ell^{-d\eta})$ in noisy movie KL for some $\eta>0$. The R144 uniform antisymmetric witness still works on such a row. Thus both the scalar and rotational interacting fields can be observed through mesoscopic local windows, both become Gaussian to the stated noisy-law accuracy, but the selected rotational orientation retains an arrow.

A stronger control also matches the full equal-time two-channel covariance and both diagonal lag functions, rather than merely the per-channel SNR. For a non-self-conjugate Fourier pair take normalized cosine $c$ and sine $s$: compare allowed $(c\cdot\phi_1+Z_1,\lambda c\cdot\phi_2+Z_2)$ with blind $(c\cdot\phi_1+Z_1,\lambda s\cdot\phi_1+Z_2)$. Spatial translation and inversion give the cosine/sine covariance equalities, and internal rotations give equal diagonal component covariances. Reflection still makes the blind history exactly reversible. For localized differential windows in $d\ge2$ the same construction uses two orthonormal-norm signed weights proportional to $z_1\psi(z)$ and $z_2\psi(z)$ in a site-centered radial compact bump; lattice coordinate exchange and spatial reflection give the corresponding equalities. Both have the same bounding footprint. This does not claim equal non-Gaussian one-frame distributions, and the duplicate-row per-channel SNR control remains appropriate for the uniform mode.

For the two-frame allowed Gaussian comparator, standardize the two observed channels to unit equal-time variances. With normalized lag block $\begin{pmatrix}r&s\\-s&t\end{pmatrix}$, the comparator reversal KL is exactly

$$
 I_G=2s^2\left[\frac1{(1+r)(1-t)-s^2}+\frac1{(1+t)(1-r)-s^2}\right].
$$

This covariance calculation is not the exact finite-volume nonlinear KL; the preceding comparison controls their difference.

### Selecting the measurement before measuring

Let $S$ be the true same-component static covariance. Among two linear sensor directions with matched amplitude SNR $\varrho$, the maximum guaranteed lower bound on the coefficient above is obtained by selecting the dominant absolute eigenvector of $S^{-1/2} B S^{-1/2}$ and using that spatial direction in both internal components. The achieved coefficient is at least $1/(1+n\varrho^2)$ of the actual optimal coefficient among these cameras; in the weak-readout limit the relative guarantee tends to one. This criterion is physically testable from static time-even calibration and the known dynamical coupling. It differs from adding more channels or adjusting noise in response to whichever camera happened to win.

Deterministic two-site calculations with spatial coupling and a genuinely quartic non-Gaussian Gibbs law confirm the current and Fisher formulas by independent static quadrature; two independent generator constructions and degree-increasing finite matrix exponentials agree on the finite-lag witness. These are mathematical numerical checks on a stated illustrative model, not physical acquisitions or a critical confirmation.

## 5. Thermodynamic identifiability with exactly zero observable arrow

For the same M2, suppose the Hamiltonian, bath and dissipative mobility are known, while the symmetric matrix $A=gB$ is the only unknown irreversible coupling (or $B$ known and only scalar $g$ unknown). The stationary Gibbs law is independent of it. Write the true generator as $L=S_d+\mathcal A$, with symmetric $S_d$ and skew $\mathcal A$. For a real even observable $f=w\cdot\phi_1-\mathbb E[w\cdot\phi_1]$, its true covariance $C_f(t)=\langle f,P_t f\rangle$ obeys

$$
 C_f''(0+)=\|S_df\|^2-\|\mathcal A f\|^2.
$$

Let $M=\mathbb E(\nabla_1H)(\nabla_1H)^T=\mathbb E(\nabla_2H)(\nabla_2H)^T$, known from the Gibbs law. The deficit $d(w)=\Gamma^2 w^TMw-C_f''(0+)$ equals $w^TA M A w$. The full physical EPR is $2\operatorname{tr}(A M A)/(\Gamma T_b)$.

**Theorem 3 (constrained hidden-dissipation optimum).** Given the entire even-component observed law, all models compatible with it inside the above constrained interacting M2 class have the same physical EPR, although the observable reversal KL is exactly zero for every duration. If $B$ is known, a single mode with $Bw\ne0$ already fixes $g^2$; if $A$ is arbitrary symmetric, a complete even-component spatial basis suffices by summing curvature deficits. Consequently the minimum and maximum compatible EPR coincide. A bounded finite-lag curvature remainder delivers an explicit error interval for noisy data. If only a partial curvature matrix is known, there is a sharp lower bound in the unconstrained symmetric-$A$ subfamily, with an explicit PSD matrix attaining it; this does not imply the same bound is sharp for the entire partial path law.

This result is intentionally model-dependent. Arbitrarily hidden motors can preserve an observed path law while increasing dissipation without limit, and a general reversible observed law does not universally imply a positive hidden EPR. Prior work on the variance sum rule derives EPR from position-correlation curvatures and force moments [7], whereas compatible hidden-network lower bounds are well-established [8]. Dechant, Garnier-Brun and Sasa [13] already derive dissipation bounds from time-symmetric observations in steady diffusion systems even when there is no observable time asymmetry. Here the distinguishing result is the exact compatibility optimum in an explicitly reflection-blind interacting field, not a claim to originate curvature-based EPR inference.

### Finite record cost even when arrow detection is impossible

In the specified positive-mass nearest-neighbor subclass with known Hamiltonian, bath and mobility, and bounded unknown scalar $g$, the same reversible noisy camera can estimate the full entropy *density* at a volume-independent record cost. Write $K_N=\mathbb E H_{UU}\ge r$, $k_N=(\Gamma N)^{-1}\mathbb E\operatorname{tr}\nabla^2H$ (uniformly bounded), so that $s_N=k_Ng^2=k_N[\Gamma^2-C_U''(0+)/(T_bK_N)]$. These static quantities are assumed known from the model or independently calibrated. For a fixed integer $p\ge1$, a one-sided $p+2$-frame covariance stencil estimates $C_U''(0+)$ with bias $O(h^p)$ and per-independent-movie variance $O(h^{-4})$. Both constants are uniform over volume and normalized spatial rows: every fixed power of the true generator acting on a site observable produces a finite-support polynomial, and Gibbs Poincaré bounds the $L^2$ norm of the normalized weighted sum uniformly. Consequently choosing physical delay $h=\Theta(\varepsilon^{1/p})$ attains entropy-density error $\varepsilon$ with a fixed failure bound from $O(\varepsilon^{-2-4/p})$ independent noisy movies, uniformly in volume. For any fixed exponent increment above two, a sufficiently large but fixed stencil order achieves that upper rate. Derivative-order constants, acquisition of independent stationary records and static calibration costs are not removed; a fixed minimum frame spacing is also not assumed. The direction error of the same camera is nevertheless exactly one half at every sample count.

## 6. Independent microscopic boundary and discussion

The preselected adaptive vision-cone Ising model [9] uses pre-update local couplings and sequential typewriter updates. The correct reverse protocol reverses the site update order. At nonzero nonreciprocity its actual local two-site four-flip cycle has nonzero affinity. The correct reverse scan yields a strictly positive two-frame local endpoint relative entropy bound (observing the two sites and their fixed immediate context), and a volume-proportional lower bound for the full scan's protocol KL by summing disjoint pairs. At reciprocal coupling all single-site kernels have common Gibbs detailed balance and this correctly reversed scan has exactly zero arrow. This provides a separate analytic mechanism check; we do not infer thermodynamic heat in the absence of a physical local detailed-balance statement, or claim this is the original required independent critical experiment.

Our results distinguish **three questions**: whether the full system dissipates, whether an observation can detect the arrow, and whether that observation identifies dissipation under physical constraints. In the scalar field they separate through large-scale Gaussianization with reversible covariance; in the rotational field even Gaussianized infrared movies can preserve a nonzero arrow through an antisymmetric dynamical covariance. Symmetry and sensor geometry, rather than Gaussianity alone, decide which information survives. In particular, a reversible observed movie can supply time-even information that identifies a hidden irreversible coupling. Measurement selection and thermodynamic inference should therefore be reported separately.

The original critical program remains open. A true three-dimensional fixed-drive critical family, independent dynamic exponent $z$, two distinct positive information exponents, and the EPR singular term after UV-background removal have not been established. The explicit interval of Theorem 1 excludes a narrow but volume-independent noncritical region; it does not exclude a deeper shifted critical point. A separate compensated-field calibration is not equivalent to the original zero-field family and is not pooled here. A separate deep-mass reduction does hold over the full originally studied negative-mass interval: in the actual sharp-sphere model, Fourier components with $|k|\ge1/4$ contract at physical rate at least 0.0855 when their low-mode forcing path and high-mode Brownian driver are held identical. The true low-mode integrated drift admits an exponential remote-high-initialization error bound uniform in volume, through the same signed weighted difference energy. This isolates slow feedback in the remaining history-coupled infrared dynamics, rather than an independent ultraviolet memory with identical low history. It does not imply contraction of the full system, since different low histories can induce different high responses, and it does not permit independent conditional high noise or a Gibbs replacement. The relocated critical point remains undecided.

The present manuscript is deliberately a noncritical and finite-model result, with two separately specified thermodynamic-limit bounds; it does not assert a new critical universality class.

## References

[1] F. Caballero and M. E. Cates, Stealth entropy production in active field theories near Ising critical points, *Phys. Rev. Lett.* 124, 240604 (2020). [DOI](https://doi.org/10.1103/PhysRevLett.124.240604).

[2] C. Nardini et al., Entropy production in field theories without time-reversal symmetry: quantifying the non-equilibrium character of active matter, *Phys. Rev. X* 7, 021007 (2017). [DOI](https://doi.org/10.1103/PhysRevX.7.021007).

[3] A. Raju et al., Information loss under coarse graining: A geometric approach, *Phys. Rev. E* 98, 052112 (2018). [DOI](https://doi.org/10.1103/PhysRevE.98.052112).

[4] Dissipative timescales from coarse-graining irreversibility (2023). [Primary paper](https://arxiv.org/abs/2305.16197).

[5] R. Bauerschmidt and B. Dagallier, Log-Sobolev inequality for the φ⁴₂ and φ⁴₃ measures. [DOI](https://doi.org/10.1002/cpa.22173); [arXiv](https://arxiv.org/abs/2202.02295).

[6] Logarithmic Sobolev inequalities for non-equilibrium steady states. [Primary paper](https://arxiv.org/abs/2309.07858).

[7] I. Di Terlizzi, M. Baiesi and F. Ritort, Variance sum rule: proofs and solvable models, *New J. Phys.* 26, 063013 (2024). [DOI](https://doi.org/10.1088/1367-2630/ad4fb9).

[8] Tightest bound on hidden entropy production from partially observed dynamics (2021). [DOI](https://doi.org/10.1088/1742-5468/ac150e).

[9] M. Akritidis et al., Fate of the Ising universality class under nonreciprocal interactions, adaptive vision-cone v2 (2026). [Primary paper](https://arxiv.org/html/2606.06981v2).

[10] M. Carosi et al., Time irreversibility and entropy production in non-Hermitian Model A field theories, *J. Stat. Mech.* 113206 (2026). [DOI](https://doi.org/10.1088/1742-5468/aeba70).

[11] A. B. Duncan, T. Lelièvre and G. A. Pavliotis, Variance reduction using nonreversible Langevin samplers, *J. Stat. Phys.* 163, 457–491 (2016). [DOI](https://doi.org/10.1007/s10955-016-1491-2).

[12] CLT for NESS of a reaction-diffusion model. [Primary paper](https://arxiv.org/abs/2211.04835).

[13] A. Dechant, J. Garnier-Brun and S. Sasa, Thermodynamic bounds on correlation times (2023). [Primary paper](https://arxiv.org/abs/2303.13038).

## Figure 1

![Dissipation, observation and constrained inference](figures/overview.svg)

**(a)** Theorem 1: analytic bounds, not a synthetic scaling curve or an estimated critical exponent. **(b)** Strict outward one-sided R3 KL bounds for the original continuous active steady-state reference; arrows do not represent full confidence intervals. **(c)** Exact short-window coefficient in the illustrative true non-Gaussian two-site O(2) field: static direct integration of the current and the independent Fisher evaluation coincide; dashed line shows leading weak-gain quadratic guide, not a fit over all gains. **(d)** Direct full entropy rate and reconstruction from the even-coordinate covariance curvature in the same model; all those even observed paths are exactly reversible by reflection. Numeric checks are deterministic; no new physical trajectories were acquired for the illustrated E/F examples.

## Reproducibility and limitations

The full pre-registered gate decision, exact immutable references and independent execution logs are in the parent `final_20261231` folder. In a clean directory, 80/80 independent algebraic checks and 20/20 upstream receipt hashes, plus explicit-window, delay/grid and joint-window/probe-limit checks, passed. The original R127 and R122 certs, the E/F example computations and their stored outputs were reproduced (R122 and three E/F JSON receipts byte-identical). This does not re-create all historical physical raw blocks or open any original confirmation set. The full R3 statistical risk is conditional on earlier mathematical/numerical/old reference events; no new independent trajectory CI is claimed. The full proof and data must be independently reviewed before submission. See `SUPPLEMENT_PROOF_MAP.md` for the compact proofs, source locations, and gate boundaries, and `../G_NOVELTY_AUDIT_ZH.md` for the literature comparison.