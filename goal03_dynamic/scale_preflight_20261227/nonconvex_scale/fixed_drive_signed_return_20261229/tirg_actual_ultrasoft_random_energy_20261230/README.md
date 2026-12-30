# True slow-slice local density regularity and actual ultrasoft random-direction energy

Original fixed-drive zero-field continuous M1, original Fourier cutoff and physical time. Analytic only. This directly addresses the unresolved local/state-dependent gradient damping in the first gate. It does NOT establish a uniform contraction of the entire low band or Gate D PASS.

## 1. Actual weighted local scalar density cap, independent of the slice probability

The unweighted actual stationary field at a point has a bounded scalar density (1005d6f), but using the unweighted density with a critical-slice gate would multiply its cap by the inverse gate probability. The following removes that penalty in the true slow-slice LIMIT, not by assuming a conditional stationary Gibbs law.

Let Zcrit=(q-Eq)/sqrt S, q constant Fourier mode. Take a regular true microscopic-slow critical candidate as in 272f/ed69d4; let a(Zcrit) be bounded Lipschitz nonnegative with positive asymptotic average and E_a its normalized expectation. All actual weighted global moment bounds (including the improved gradient bounds of 1005d6f) transfer. Spatial translations remain exact because the weight is a function of the constant mode, so at any fixed spatial point x,
 E_a |b(psi)(x)|² = E_a ||b||² <= 11.829²+o(1).
For any fixed smooth compactly supported test phi of the scalar U=psi(x), the exact actual generator is
 L phi(U)=b(psi)(x) phi'(U)+n phi''(U), n=N/V ->4pi/3.
Its unweighted second moment is uniformly bounded, even without a uniform pointwise higher local force moment: actual translation and bounded global force L² suffice since phi' and phi'' bounded. As in the weighted stationary moment lemma, integrate L phi on a fixed physical time window with the bounded initial label a(Zcrit(0)), then replace by a(Zcrit(t)) using actual microscopic normalized slowness and Cauchy. Hence E_a L phi ->0.

Weighted U is tight by E_a U², and the actual signed drift measures mu_R(B)=E_a[b(x) 1_{U in B}] are tight by Cauchy. On each subsequence pass to weak limits p (probability) and mu=g p with integral g² dp<=11.829² by the dual L² inequality. The exact limiting weak equation is n_infty p''-(g p)'=0. The resulting distribution n_infty p'−g p is constant; that constant is zero by testing translates of a fixed smooth compact bump towards infinity, since both p and mu finite. A finite measure whose distributional derivative is finite is an absolutely continuous BV density in one dimension (e.g. mollify, uniform local BV compactness). Thus p'=g p/n_infty and
 I(p)=int (p'/p)² p <= (11.829/n_infty)².
Since int |p'|>=2 sup p and int|p'|<=sqrt I, every such limiting weighted scalar density satisfies
 **sup p <1.413.**
This is a genuinely uniform asymptotic cap for EACH actual regular slow critical slice, not 1.413 times the inverse gate probability. The result concerns fixed regular weights of the true slow label (also uniform over families of weights with common Lipschitz, amplitude and mass bounds). It is not an asserted bound for every individual finite-R q-conditioned density or arbitrary derivative-dependent weight. For fixed epsilon it gives limsup E_a 1_{|psi(x)|<=epsilon} <=2(1.413) epsilon.

The statement also transfers the local sample Fisher trace bound to regular weighted slices. For any fixed number of distinct points on the Fourier-orthogonal sampling cube grid from 53ed8af, covariance of the physical sample noise is 2D_s where D_s is uniformly positive (>=m_grid³/V I), and the actual weighted sample drift has squared moment O(number of points). Along subsequences, weak stationary identities for each bounded smooth compact test follow by the same label/slowness argument and L². The limiting stationary probability solves div(D_s grad p−g p)=0, with actual conditional drift g in L²(p). Convolution with a positive smooth mollifier gives smooth stationary density and averaged drift with the same weighted L² bound by conditional Jensen. Integrating the smoothed equation against log p with cutoffs and taking the weak limit gives
 E ||D_s^(1/2) grad log p||² <= E ||D_s^(-1/2) g||².
This is the usual stationary entropy/Fisher inequality, valid despite a circulating marginal current. It gives ordinary trace I<=C number of sample sites, without claiming an exponentially concentrated local energy. For m>2 such a trace even gives the radial small-ball inequality P(||U||<=epsilon sqrt(m))<=epsilon² m I/(m−2)² by distributional integration by parts with U/||U||² and Cauchy (regularize); the resulting bound is only O(epsilon²), not exp(-c m).

## 2. New core input: actual energy in *every* direction of an ultrasoft Fourier span, allowing the direction to depend on the actual field

The previous local sample and moment controls do not imply an energy bound for arbitrary actual state-dependent tangent directions. There is, however, a direct genuine noise argument for a subextensive soft subspace of sufficiently low rank, which does not invoke conditional Gaussian dynamics or a stationary Gaussian field.

Let L_R be any deterministic Fourier subspace consisting of complete real conjugate pairs, rank r>=1. Then ||v||_infty<=sqrt(r)||v|| (sum of basis squares r). For each fixed deterministic unit v in L_R, at any stationary physical time t and T>0 write the true SDE identity
 psi_t=psi_(t-T)+sqrt(q0)(W_t-W_(t-T))+int_(t-T)^t b_s ds,
 q0=2/V.
The fresh Brownian increment is independent of the complete actual initial state. The weighted vector v[psi_(t-T)+sqrt(q0)(W_t-W_(t-T))] is conditional noncentral Gaussian in the finite-dimensional product-frequency space (not the actual final field law). Covariance Sigma_v has trace exactly q0 T N||v||²=2n T, and op norm <=q0 T ||v||_infty² <=2 T r/V. Multiplication by v is kept *after* the original Fourier noise; no extra independent point noises are invented.

For any Gaussian shift with covariance Sigma of trace a0 and operator upper sigma, E exp(-lambda ||Y||²)<=det(I+2lambda Sigma)^(-1/2) uniformly in the deterministic shift (also valid for a degenerate finite-dimensional covariance). With lambda=1/(2sigma), log(1+x)>=x/2 on [0,1], this gives
 P(||Y||²<=a0/4)<=exp(-a0/(8sigma)).
Consequently at every such stationary time,
 **P( ||v(psi_(t-T)+sqrt(q0)Delta W)||² <= nT/2 ) <= exp(-n V/(8r)).**
This probability is computed before any actual direction selection and does not assume the actual drift integral independent of the Brownian increment.

Let n0=4.188, and take a deterministic B>=1, T=n0/(32 r B²). On the event actual ||b_s||<=B throughout [t-T,t], the drift term weighted by v has norm <=sqrt(r) B T=sqrt(n0 T/32). On the complementary Gaussian good event the fresh Gaussian plus shift has norm >=sqrt(n0 T/2). Thus true ||psi_t v||>=3 sqrt(n0 T/32). In addition, on actual Z_field(t)<=Z_*=8.28 the seminorm v->||psi_t v|| is Lipschitz on L_R with constant sqrt(r Z_*).

Take a deterministic unit sphere net of radius delta=sqrt(n0 T)/(16 sqrt(r Z_*)) (size <=(1+2/delta)^r). Its logarithmic size O(r log(2r)), with constant depending on B. Gaussian failure union bound is exp(O(r log(2r))-n0 V/(8r)). Therefore if r² log(2r)=o(V), on the two actual drift/energy good events, outside that probability,
 **inf_(v in L_R, ||v||=1) ||psi_t v||² >= n0 T/16 = n0²/(512 r B²).**
The inf is pathwise, so it covers any data-/history-/gradient-dependent direction in the deterministic span, without assuming direction independent of field. The net loss is conservative. This is qualitatively different from E||psi v||² for fixed v. It proves actual ultrasoft random weighted mass cannot be zero, with an explicit but small rank-dependent lower.

There are two distinct actual probability versions:
* Without invoking any all-path drift estimate: actual E||b||² <= B0² (B0=11.829 eventually) and stationary Cauchy imply E||int b||²<=B0² T². Markov gives probability <=(B0/B)² that ||int b||>B T. This replaces the drift event in the proof verbatim. For every desired fixed probability tolerance, choose B sufficiently large, yielding a positive corresponding lower of order 1/r on a typical actual stationary time, using only the actually proved second moment.
* For the original polynomial time windows, the independently archived actual path force lemma used in a27605f section 3 supplies for each requested inverse-power and polynomial window exponent a finite B independent of R, with ||b_s||<=B throughout except that inverse-power probability. Z<=8.28 path cap from 1005d6f. Under that actual input, apply the above deterministic net and Gaussian bound at a polynomially fine time grid (e.g. h=R^-8). Between neighboring nodes the true field L² displacement is bounded by B h plus Brownian sup increment. The latter has every fixed probability Lp norm O(sqrt h) by q0 N=O(1) and BDG; union at sufficiently high fixed p gives o(1/r) with arbitrarily large fixed inverse-power confidence. Since ||v||_infty<=sqrt r, weighted displacement is then o(r^-1/2), preserving e.g. half the displayed squared threshold. This yields a time-uniform actual lower c_(M,window)/r with polynomially small failure; its constant CAN depend on the requested tail/window exponent through B. We do not claim one fixed B for all tail exponents.

The rank condition includes every fixed soft span and any span of modes |p|<=R^alpha with alpha<1/2 in three dimensions (rank~R^(3alpha)). It does not include the entire fixed physical low band |p/R|<.19, whose rank is proportional to V.

## 3. Why this is not yet deep-window contraction: a deterministic obstruction to using scalar moment floors as uniform local coercivity

The actual noise lower is of order 1/r and can be much smaller than 6|tau| at the hardest mass. It cannot on its own prove uniform negative adjoint curvature, nor high+low joint response. In fact a rank-independent *deterministic* bound derived only from currently certified global Z,Q,G scalars is false, even for growing ultrasoft spaces.

Construct real smooth functions F,G on the angular three-torus with disjoint supports, ||F||_2=||G||_2=1, and int F^4<=3 (smooth approximations of a normalized half-torus plateau suffice). Approximate both by real Fourier truncations F_R,G_R at integer radius L_R=floor(R^(1/4)); smoothness gives uniform convergence. Let p_R=floor(R/2) along x, define retained real psi_R=2 F_R(theta) cos(p_R theta_x), v_R=G_R/||G_R||. All original Fourier cutoff constraints hold eventually, psi_R has zero mean, and v_R lies in a growing ultrasoft band of rank O(R^(.75)). Riemann integration or exact high-carrier orthogonality gives
 Z_field ->2, G_field ->.5, Q ->6 int F^4<=18, G2 ->.125,
 A_nonzero->2.
These are compatible with the actual global numerical caps/floors (e.g. Z<=8.28,Q<=157,G>.344,A_nonzero>.712, and even the stationary expected G2 cap as a scalar number). Yet
 ||psi_R v_R||² <=4 ||F_R G_R||²/||G_R||² ->0
since F G=0. These are admissible deterministic configurations, not sampled actual stationary states; no assertion of their actual probability. The example is exactly why one cannot insert unconditional global moment values into the state-dependent low-gradient energy of 7060542 as if spatial uniformity had been proved. It is consistent with the actual probabilistic lower above, whose rank-dependent threshold tends to zero and whose proof genuinely uses the dynamical noise.

## Decision

New true weighted local density and finite-sample Fisher bound for regular slices; new actual uniform random-direction local mass lower on ultrasoft spans, with explicit rank and probability scope; and a deterministic obstruction to replacing the missing local estimates by global moments alone. The exact low-sector backward gradient action and deep original fixed-drive criticality/no-go remain open. In particular an ultrasoft local lower alone does not remove the existing low-history cross response or guarantee the actual dynamical exponent. Next seek an actual local energy concentration/weighted derivative estimate strong enough at fixed physical low cutoff, or a genuine critical fixed point. No physical acquisition, collaborator task, or confirmation access; no Gate D PASS.
