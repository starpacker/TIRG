# Spatial Gaussianization, observable arrows and hidden dissipation in driven interacting fields

**Research manuscript — 31 December 2026.** This is the compact scientific alternative to the originally planned critical TIRG study, for project-lead and independent proof review. Authorship and journal choice are not finalized. It makes no claim that the original critical Gate D or downstream formal critical gates passed.

## Abstract

Dissipation, direction discrimination and thermodynamic inference are distinct properties of observed dynamics. We establish a quantitative separation in two genuine interacting stochastic fields using fixed physical sampling times and noisy coarse measurements. For a three-dimensional driven scalar field, in an explicitly certified noncritical mass interval, extensive physical entropy production coexists with vanishing reversal relative entropy of noisy spatially coarse movies. The bound allows a polynomially growing number of measured modes and localized mesoscopic averages. A multivariate comparison of true transition martingales, after the physical Gaussian measurement channel, controls the full observed probability law without substituting Gaussian hidden dynamics. Conversely, a rotational interacting two-component field also Gaussianizes under spatial coarse graining, yet an equal-resource camera retains a nonzero arrow because its dynamical covariance is antisymmetric under time reversal. A reflection-invariant camera is exactly blind. One uncertain global handedness bit can make the entire movie reversible while preserving the full joint single-frame law and both individual-channel history laws; partial calibration imposes an exact single-record detection floor. Under specified model constraints, its time-even covariance nonetheless identifies the hidden entropy-production density with a volume-uniform finite-record cost. Thus spatial Gaussianization is not equivalent to observational reversibility, and observational reversibility is not equivalent to thermodynamic non-identifiability.

## Introduction

A stationary dissipative system breaks physical time reversal, but a camera sees only a marginal distribution of selected, often noisy, spacetime observations. Hidden entropy production, its coarse-grained observable lower bounds and the scale dependence of thermodynamic irreversibility have been studied in active fields and stochastic networks [1–4]. A Gaussian time series can itself be irreversible when its multivariate lag covariance is not symmetric [5,6]. However, this covariance criterion does not establish whether real interacting fluctuations become Gaussian under coarse graining, how much arrow information disappears at a fixed physical sampling interval, or whether an exactly reversible observed record can still constrain the magnitude of hidden dissipation.

We address those questions for two interacting field models in explicit noncritical parameter regimes. The first is a driven scalar field with a sharp physical Fourier cutoff, non-Gibbs stationary law and fixed irreversible gradient drive. The second is a rotational quartic lattice field with a Gibbs stationary density but a nonzero circulating probability current. The contrast is not a comparison of two critical exponents in one model; it isolates the roles of Gaussianization, covariance symmetry and known physical constraints.

We define the observed reversal information of a movie by $I_C=D_{\mathrm{KL}}(C_*P\Vert C_*P^{\mathrm{rev}})$, where the full process is stationary, fields are even under time reversal, the drive is held fixed and sensor noise is identical in both directions. For diffusion coefficient $D$ and steady current velocity $j=b-D\nabla\log\rho$, the full physical entropy rate is $\dot{\mathcal S}=D^{-1}\mathbb E\|j\|^2$. The full stationary path over duration $T_w$ has reversal KL $T_w\dot{\mathcal S}$. Data processing ensures $I_C\le T_w\dot{\mathcal S}$, but says neither how fast $I_C$ vanishes nor what parameter values remain compatible with a reversible record.

![Figure 1. Three distinct properties of a coarse-grained record. (a) Analytical scalar M1 bound: physical dissipation remains extensive while a sufficiently coarse noisy local camera loses its reversal information at fixed physical times. (b) Gaussianized rotational M2 has matched equal-time-covariance controls with zero or strictly positive observable arrow. (c) In the specified known-model class, an exactly reversible camera's time-even covariance identifies entropy density, with a volume-uniform independent-record cost. Diagram schematic, not measured scaling curves.](figures/concept.svg){ width=100% }

## 1. Real scalar-field dissipation survives coarse graining of the observable arrow

Take a periodic cube of side $2\pi R$ with normalized spatial Haar measure, $V=R^3$ (a proportional volume convention), and sharp real Fourier projection $P_R$ onto $|k|\le1$ in physical units. Define $K=-\Delta$. The driven scalar field has dynamics

$$
dX=\big[(-9K+\beta)X-P_RX^3/18+aP_R|\nabla X|^2\big]dt+\sqrt{2/V}\,dW,\qquad a=.18\sqrt3.
$$

The fixed external field is zero; $\beta=-\tau\ge0$ is the magnitude of negative bare mass. The stationary law is not assumed Gibbs, and all statements below use the true nonlinear process.

**Theorem 1 (noncritical separation with explicit regime).** For the common verified threshold $R\ge 10^6$ and $0\le\beta\le 1/800$, the stationary law has a volume-uniform logarithmic Sobolev constant $C<1000$ in the convention $\operatorname{Ent}_\mu f\le CD\mathbb E(|\partial f|^2/f)$, $D=1/V$. Centered real Fourier variances obey $V\operatorname{Var}X_k<2000$ and the centered physical semigroup norm decays at rate at least $1/2000$. The true normalized infrared structure factor is flat on bands tending to zero physical wavenumber. For this same family,

$$
 2.4\times10^{-9}V<\dot{\mathcal S}_R<130.3452V .
$$

For a noisy movie at a fixed finite symmetric grid of **physical** times, normalize sensor signals by the passive-reference standard deviation and whiten the fixed Gaussian noise. Suppose its scalar dimension is $d_R$, the spatial source rows have bounded whitened normalized operator norm, and the union of resolved real modes has size $m_R$, with $\delta=m_R/V\to0$. There are positive constants $a_0,A$, independent of $R,d_R$, such that

$$
 \operatorname{TV}(P_C,G_C)\le A d_R\delta^{a_0},
 \qquad
 I_C\le A d_R\delta^{a_0}[d_R+1+\log(1/\delta)]
$$

when the TV upper is sufficiently small. Here $G_C$ is the reversible Gaussian with the *actual observed* covariance. In particular, with $d_R\le \delta^{-a_0/4}$ the noisy reversal KL is at most $A\delta^{a_0/2}$. A polynomially increasing number of individually measured low Fourier modes can therefore remain time-reversal blind in the limit. The power and window endpoint are sufficient analytic bounds, not estimates of a critical exponent or phase transition.

The result is not confined to global Fourier components. A smooth localized average of physical radius $\ell\to\infty$, $\ell/R\to0$, has effective Fourier participation $\max(1,(\sum_k|c_k|)^2)/V\le C\ell^{-3}$ for its normalized spatial source. Projection onto the original sharp sphere preserves this bound up to a bounded normalization. For a sufficiently slowly growing polynomial number of disjoint localized windows with bounded whitened spatial operator norm, the same theorem yields $I_C\le A\ell^{-3a_0/2}$; the finite nonzero physical frame interval is unchanged. This concerns averaging length, not merely increasing box volume while holding a global Fourier readout. It does not imply arrow loss at fixed microscopic resolution.

### Derivation

The actual LS proof, distinct from the reversible Gibbs φ⁴ theory and general nonequilibrium LS settings [10,11], exploits the common tangent metric, true entropy-tilted path and thermal noise; it does not use a Gibbs stationary ansatz. The certified noncritical window and directed arithmetic are given in Supplement S1. A solenoidal curl test, true Fisher trace and cutoff geometry prove positive extensive EPR. An upper follows by current orthogonality to gradients and the true quartic moment.

For the movie comparison, decompose its centered latent coordinates into true transition martingales over a recent physical history and exponentially small conditional means from the remote past. The true Hessian fourth-trace inequality controls bracket fluctuations: for each pair of individually normalized source rows, the bracket density variance is at most $Ce^{CL}\delta^{1/2}$ over a history of length $L$.

Let $M$ be the vector martingale, $Q_t$ its bracket, and $A_t=\mathbb E\dot Q_t$. For any bounded test function $f$, evolve the Gaussian-convolved test with covariance $B_t=I+\int_t^T A_s ds$. Its spatial Hessian has Frobenius norm at most $\sqrt2\|f\|_\infty$, independently of dimension, by the Gaussian quadratic-moment identity and $B_t\succeq I$. Itô's formula gives

$$
 |\mathbb E f(M_T+Z)-\mathbb E f(G)|\le
 2^{-1/2}\|f\|_\infty\int\mathbb E\|\dot Q_t-A_t\|_F dt ,
$$

with $Z$ the physical Gaussian measurement noise and $G$ the centered Gaussian of covariance $I+\mathbb E Q_T$. Replacing the martingale by the actual signal and its covariance costs at most a constant times $d_R e^{-cL}$. Taking $L$ proportional to $\log(1/\delta)$ gives the stated smoothed TV bound. This is a multivariate comparison, not a joint Wasserstein estimate asserted from scalar projections.

In the actual scalar field, spatial translation and inversion imply that the two-time Fourier covariance is diagonal across distinct wavevectors and scalar within each real cosine/sine pair. For the same spatial rows at each frame, the actual movie covariance is therefore invariant under temporal reversal. The matched Gaussian is reversible without a Gaussian latent-dynamics assumption. True stationary LS gives directional sub-Gaussian tails. Gaussian smoothing also supplies a common density envelope: in $d_R$ whitened dimensions, $\log(p/q)$ is bounded in absolute value by $(\|y\|^2+C d_R)/2$. Splitting the KL integral at a radius of order $\sqrt{d_R+\log(1/\operatorname{TV})}$ yields $I_C\le C\operatorname{TV}[d_R+1+\log(1/\operatorname{TV})]$. Source Fourier l1 control replaces union size by the effective participation for localized windows. The detailed proof and explicit single-exponential time bound are in Supplement S11–S13.

A separate finite-volume benchmark establishes the observation dependence directly. For the archived R3 continuous active steady-state reference and original five-frame engineering $h=.004$ protocol, two fixed cameras with matched resources satisfy the strict outward bounds $I_A\le50.166842<50.730700\le I_B$ in micro-nat. Under prior archive certificates and the exact independent-record error comparison, $N_B\le28200<28231\le N_A$ for equal-prior target error $0.2$. This is not an extrapolation of the small noncritical-mass theorem or a critical exponent result. At fixed engineering frame gap the physical interval increases as $(R/3)^2$; its separate additional time-sampling loss is accounted for in Supplement S2 rather than mixed into spatial coarse graining.

## 2. Gaussianized rotational fields can retain a detectable arrow

Consider the true two-component quartic lattice field at fixed spatial spacing in dimension $d$, with extensive energy

$$
 H=\frac{\kappa}{2}\sum_{\langle ij\rangle}|\Phi_i-\Phi_j|^2
    +\sum_i\left[\frac r2|\Phi_i|^2+\frac u4|\Phi_i|^4\right],
$$

and dynamics

$$
 d\Phi=(-\Gamma I+gJ)\nabla H\,dt+\sqrt{2\Gamma T}\,dW,\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}
$$

acting sitewise. Here $r,u,\Gamma,T,\kappa>0$ and $g\ne0$ are fixed; $N$ denotes site count. Gibbs $\rho\propto e^{-H/T}$ is the exact stationary law. The irreversible current $j=gJ\nabla H$ is generically nonzero although it preserves this density. Internal reflection of component 2 maps the actual process with fixed $g$ to its Gibbs adjoint. For an arbitrary reflection-invariant observation, the observed forward and reverse laws are exactly equal.

The true full-state EPR is

$$
 \dot{\mathcal S}_N=\frac{g^2}{\Gamma}\mathbb E\operatorname{tr}\nabla^2H=\Theta(N),
$$

bounded below by $(2rg^2/\Gamma)N$ and above by $(g^2/\Gamma)[2(r+2d\kappa)+8uT/r]N$. These are exact Gibbs integration and convexity inequalities. No criticality is assumed.

Use a normalized real spatial direction $w$ and $U=w\cdot\phi_1,V=w\cdot\phi_2$. Compare noisy $C_+=(U+Z_1,\lambda V+Z_2)$ and $C_0=(U+Z_1,\lambda U+Z_2)$, fixed independent Gaussian noise variances $\sigma_j^2>0$ and $0<\lambda\le1$. Both have the same footprint, sensor count, channel gains, noise and marginal per-channel SNR. By internal reflection $I_{C_0}=0$ for every history. The true cross-time witness $F(h)=\mathbb E(U_0V_h-V_0U_h)$ has $F'(0)=2gT$. Let $K_*=r+4d\kappa+4uT/r$ and $M_*=(\Gamma^2+g^2)TK_*$. Gibbs integration and the actual generator's $L^2$ contraction give $|F''(h)|\le2M_*$, so $|F(h)|\ge |g|Th$ for $0<h\le |g|T/M_*$. This is a positive physical delay independent of system volume.

**Theorem 2 (uniform observation selection).** With $s_1^2=T/r+\sigma_1^2$, $s_2^2=\lambda^2 T/r+\sigma_2^2$ and the fixed delay above,

$$
 I_{C_0}=0,\qquad
 \frac{\lambda^2g^2T^2h^2}{64s_1^2s_2^2}\le I_{C_+}
 \le\frac{4\lambda^2T}{r\sigma_2^2}.
$$

The lower is a Hellinger comparison from the noisy antisymmetric product witness, and the upper follows by exact reflection coupling and conditional Gaussian KL. For fixed $h$, the optimal independent-record direction detection count has order $\lambda^{-2}$ uniformly in volume at fixed classification error. The result needs no short-time/thermodynamic limit interchange.

The duplicate-row control matches per-channel SNR but not all equal-time covariance entries. A stronger covariance-matched control exists at a non-self-conjugate Fourier wavevector: use normalized cosine and sine rows $c,s$, and compare $(c\cdot\phi_1,\lambda c\cdot\phi_2)$ to $(c\cdot\phi_1,\lambda s\cdot\phi_1)$ with the same noise. Spatial translation and inversion plus internal rotations match the full equal-time covariance and diagonal lag functions, while reflection makes the latter full history reversible. For localized differential windows in $d\ge2$, site-centered signed weights proportional to $z_1\psi(z)$ and $z_2\psi(z)$ for a radial compact bump give the analogous control by exchange/reflection symmetry. This does not claim identical finite-volume non-Gaussian one-frame joint distributions.

### Handedness calibration and a stricter matched control

A further exact matched control retains the entire joint one-frame *law* and both individual-channel *full history laws*. Orient the same second sensor by an unrecorded sign $S$ chosen once per movie, with $\Pr(S=+1)=(1+\eta)/2$, $0\le\eta\le1$. Equivalently $\eta$ is the reliability of a one-bit orientation label. The true reflection symmetry gives forward and reverse observed laws $P_\eta=(1+\eta)P/2+(1-\eta)P^{\mathrm{rev}}/2$ and $Q_\eta$ with the weights exchanged. Gibbs reflection matches the joint static law; internal $\pi$ rotation matches the entire sign-flipped single-channel history. Hardware, spatial row, gain and noise are unchanged; the calibration metadata differ. If $M=(P+P^{\mathrm{rev}})/2$ and $v=(dP-dP^{\mathrm{rev}})/(dP+dP^{\mathrm{rev}})$, then

$$
 I_\eta=2\eta\,\mathbb E_M[v\operatorname{artanh}(\eta v)],\qquad
 \operatorname{TV}(P_\eta,Q_\eta)=\eta\operatorname{TV}(P,P^{\mathrm{rev}}).
$$

For the same true two-frame physical delay, the previous product witness proves $I_\eta=\Theta(\eta^2\lambda^2)$ with volume-uniform constants (strict lower $\eta^2\lambda^2g^2T^2h^2/(32s_1^2s_2^2)$ and upper $4\eta^2\lambda^2T/(r\sigma_2^2)$). The independent-record optimum detection count is $\Theta((\eta\lambda)^{-2})$ when signs are independently resampled. At $\eta=0$ the full movie is exactly reversible. When only one uncertain orientation is used for an entire long record, its Bayes direction error is at least $(1-\eta)/2$ regardless of duration and $I_\eta\le\eta\log[(1+\eta)/(1-\eta)]$ for $\eta<1$. Both bounds are attained asymptotically: the known-orientation cross witness averaged over disjoint fixed windows is consistent by the actual uniform exponential $L^2$ mixing, so $\operatorname{TV}(P,P^{\mathrm{rev}})\to1$. An uncertain global handedness is a finite calibration bottleneck, not reduced SNR; first-channel time-even dissipation inference is unchanged. See Supplement S24 for the exact mixture and correlated-record argument.

### Gaussianization does not destroy the selected arrow

In the subfamily $0<|g|\le\Gamma$, the true interacting stationary movies also admit a quantitative Gaussian comparator. At fixed physical times, a fixed count of global Fourier or localized mesoscopic rows, of averaging volume $M=\ell^d$ for the latter, satisfies

$$
 |\mathbb E e^{i\omega^T Z}-e^{-\omega^T S\omega/2}|
 \le C(|\omega|+|\omega|^2+|\omega|^3) M^{-\delta_0}
$$

for some $\delta_0>0$, with $S$ the actual movie covariance; for global rows replace $M$ by $N$. For fixed Gaussian sensor noise this gives a positive-power error in reversal KL against the true-covariance Gaussian. Convergence of the covariance sequence is not needed. The proof uses true common-noise contraction in both global second and fourth spatial norms, local auxiliary driver balls of radius $O(\log M)$, and grouped independent block approximations after discarding a controlled corridor fraction. All auxiliary comparisons retain the underlying actual dynamics as target; neither independence of physical field sites nor Gaussian latent dynamics is assumed.

For the selected $C_+$ camera the covariance antisymmetry has a uniform positive lower at the same fixed physical delay, so its Gaussian comparator is irreversible, and its true KL stays positive as the averaging radius tends to infinity. In scalar M1, the covariance symmetry forces that comparator to be reversible and the entire noisy KL vanishes. **Gaussianization alone therefore does not determine direction detectability.** The covariance criterion itself is known [5,6]; the new statement here is a controlled comparison of actual mesoscopic interacting fields with physical sampling and sensor-resource matching.

For reference, the two-frame Gaussian comparator with unit equal-time channel variances and cross-time block $\begin{pmatrix}r&s\\-s&t\end{pmatrix}$ has reversal KL $2s^2[((1+r)(1-t)-s^2)^{-1}+((1+t)(1-r)-s^2)^{-1}]$. This is a comparator identity, not the exact non-Gaussian finite-movie KL.

## 3. The reversible camera can estimate hidden dissipation

Even complete arrow blindness does not imply thermodynamic non-identifiability. Under the specified M2 class, suppose $H,T,\Gamma$ are known and $g$ is the only unknown drive parameter. Write the true generator as a symmetric dissipative part $S$ plus skew part $\mathcal A$. For any real linear reflection-even observable $U=w\cdot\phi_1$ with stationary covariance $C_U(t)$,

$$
 C_U''(0+)=\|SU\|^2-\|\mathcal A U\|^2
          =(\Gamma^2-g^2)T\mathbb E H_{UU}.
$$

Hence $g^2=\Gamma^2-C_U''(0+)/(T\mathbb E H_{UU})$. The sign of the drive is not identified, but its full entropy rate is. Since $\mathbb E H_{UU}\ge r$, the inversion is uniformly conditioned to curvature error. The entire even observed history is nevertheless exactly reversible. All compatible values of $g$ in this known physical class have the same EPR; the compatible minimum and maximum coincide.

**Theorem 3 (finite record inference without an observable arrow).** At fixed known bath/Hamiltonian and bounded unknown $g$, choose any fixed integer order $p\ge1$. A one-sided $p+2$-frame covariance stencil for the reversible noisy camera estimates $C_U''(0+)$ with bias $O(h^p)$ and per-independent-movie variance $O(h^{-4})$, uniformly in volume and unit spatial row. The required fixed-order generator derivatives are bounded because $L^a\phi_i$ is a finite-radius polynomial and Gibbs Poincaré controls normalized weighted spatial sums. With physical spacing $h=\Theta(\varepsilon^{1/p})$, the intensive entropy rate can be estimated to absolute error $\varepsilon$ at fixed failure probability from

$$
 O(\varepsilon^{-2-4/p})
$$

independent movies, uniformly in volume. For any fixed positive increment above exponent two, one may choose a sufficiently high but fixed order. This is an achievable upper with potentially large order-dependent constants. It counts independent records, assumes calibrated static quantities and adjustable physical frame spacing, and does not control the cost of generating independent samples.

The exact compatible-class inference is model-dependent. Arbitrarily hidden degrees of freedom can increase dissipation without altering an observed process. Time-symmetric EPR bounds and force/correlation variance identities already exist [7–9]. Our result concerns the explicitly reflection-blind interacting class, the compatible-class equality, and an achievable volume-uniform record cost, not unconstrained inference from a reversible curve. Deterministic coupled two-site quartic calculations verify the Gibbs current/Fisher and curvature identities independently. The separate adaptive nonreciprocal Ising proof provides a local endpoint/sweep KL lower using its correct reverse update order; it does not serve as critical replication or thermodynamic heat evidence here.

## Discussion

The distinction between three questions is operational: does the full field dissipate, does a specific finite observation reveal direction, and does it identify dissipation given the physical model? In the true scalar field, extensive dissipation can remain hidden despite growing spatial averaging and many measured rows. In the true rotational field, the large-scale movie again Gaussianizes, but an appropriate antisymmetric dynamical covariance retains measurable direction. Even the exactly reversible rotational movie can estimate its constrained hidden dissipation density.

The original critical program is not completed. In the true original scalar model the explicit analytic noncritical window does not reach the two deeper negative-mass candidates $\beta=.15625,.234$. For that entire deeper interval, we have proved uniform physical UV high-block contraction with identical low history and high driver, a genuine lifted high resolvent analytic near zero, a bounded sign-controlled low Schur guard, and positive conditional high thermal innovation despite observing the exact low history. A genuine stationary-population bound now also pays the full field-correlated high resolvent for every deterministic low-input Fourier row, at both deep masses (uniform real Schur margin >0.018). Single arbitrary state-dependent low amplitudes combined with the high block can also be stable, and an actual divergence must pay the full local conditional field/gradient thermal matrix under rank-one noise erasure. The jointly adaptive multimode low block and its signed deterministic conditional feedback are not controlled. These reduce but do not close state-adaptive low feedback: a true shifted critical point has not been proved or ruled out. A common critical family, independent $z$, two different positive information exponents, and singular EPR with its regular UV contribution removed have not been established. No claim of a new critical universality class or journal acceptance is made.

## Evidence and methods access

The full derivations and exact gate boundaries are in [Supplement proof map](SUPPLEMENT_PROOF_MAP.md) and [research handoff](../START_HERE_ZH.md). The prior independent clean replay checked 119 pinned source hashes, 20 upstream receipts, 80 deterministic algebra entries and exact individual receipt reproductions; later R144–R165 provide further proofs and explicitly scoped retrospective static diagnostics, rather than new physical trajectories. Six additional independent collaborator arithmetic certificates were re-executed from nine exact source blobs. Original historical physical archive risks were not wholly regenerated and the confirmation set was not accessed. Before publication all claims require independent expert proof and novelty review.

## Key references

1. F. Caballero and M. E. Cates, *Stealth entropy production in active field theories near Ising critical points*, Phys. Rev. Lett. 124, 240604 (2020), https://doi.org/10.1103/PhysRevLett.124.240604.
2. C. Nardini et al., *Entropy production in field theories without time-reversal symmetry: quantifying the non-equilibrium character of active matter*, Phys. Rev. X 7, 021007 (2017), https://doi.org/10.1103/PhysRevX.7.021007.
3. A. Raju et al., *Information loss under coarse graining: A geometric approach*, Phys. Rev. E 98, 052112 (2018), https://doi.org/10.1103/PhysRevE.98.052112.
4. *Dissipative timescales from coarse-graining irreversibility*, primary paper https://arxiv.org/abs/2305.16197.
5. H. Tong and Z. Zhang, *On time-reversibility of multivariate linear processes*, Statistica Sinica 15, 495–504 (2005), https://www3.stat.sinica.edu.tw/statistica/j15n2/j15n210/j15n210.html.
6. C. Godrèche and J.-M. Luck, *Characterising the nonequilibrium stationary states of Ornstein–Uhlenbeck processes*, J. Phys. A (2019), https://doi.org/10.1088/1751-8121/aaf190.
7. I. Di Terlizzi, M. Baiesi and F. Ritort, *Variance sum rule: proofs and solvable models*, New J. Phys. 26, 063013 (2024), https://doi.org/10.1088/1367-2630/ad4fb9.
8. *Tightest bound on hidden entropy production from partially observed dynamics* (2021), https://doi.org/10.1088/1742-5468/ac150e.
9. A. Dechant, J. Garnier-Brun and S. Sasa, *Thermodynamic bounds on correlation times*, primary paper https://arxiv.org/abs/2303.13038.
10. R. Bauerschmidt and B. Dagallier, *Log-Sobolev inequality for the φ⁴₂ and φ⁴₃ measures*, https://arxiv.org/abs/2202.02295.
11. *Log-Sobolev inequalities for non-equilibrium steady states*, primary paper https://arxiv.org/abs/2309.07858.
