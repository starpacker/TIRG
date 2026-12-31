# R69 — 同一实际物理系统的固定错误率最优检测资源幂律，严格可由领先 Hermite 观测量达到

2026-12-31 10:37 Shanghai. Gate D OPEN. This independent operational result retains the original R3 steady physical system, g=.02, frozen lag .004, both 5-frame camera charge sets, and all inherited conditional physical/numerical premises of R51–53. No new physical measurements, integrations or altered acceptance protocol. The varying detector strength is a mathematical comparison for this theorem, **not physical critical scaling**.

## 1. Fixed-error detection theorem (not only a Chernoff small-error statement)

Consider the true forward/reverse latent movie pair \(P_U,Q_U=\Theta P_U\) with \(\Theta\) the orthogonal time-reversal permutation of whitened real coordinates. For mathematical detector attenuation \(\epsilon>0\), observe \(Y=\epsilon U+G\), standard Gaussian independent G. Write p and q for the observation likelihood ratios relative to \(\phi=N(0,I)\). Let \(d\) be the first nonzero time-odd Hermite degree, and \(D_d\) the difference of the two likelihood coefficients at degree d, a real pure Hermite polynomial with \(D_d(\Theta y)=-D_d(y)\). Set \(K=\|D_d\|_{L^2(\phi)}^2/2>0\). By R51–53 the actual finite R3 latent movie has a positive exponential quadratic moment and these exact forward/reverse coefficients exist.

For any fixed finite p-norm exponent \(p_*>1\), the Gaussian mixture likelihood is analytic near \(\epsilon=0\) in \(L^{p_*}(\phi)\). For example, Jensen/Minkowski with the Gaussian likelihood kernel and the fixed exponential moment bound its norm by \(E\exp[C_{p_*}|\epsilon|^2\|U\|^2]\); complex \(\epsilon\) on a sufficiently small disk is handled by its real part and the absolute quadratic exponent. The exact expansion therefore gives
$$
 (p_\epsilon-q_\epsilon)/\epsilon^d\longrightarrow D_d
 \quad\text{in every fixed }L^{p_*}(\phi).
$$
Original translation symmetry gives zero latent mean, so Jensen's inequality gives the pointwise lower bound \(p_\epsilon,q_\epsilon\ge\exp(-C\epsilon^2)\). Also \(p_\epsilon,q_\epsilon\to1\) in every fixed \(L^{p_*}\). With \(\ell_\epsilon=\log(p_\epsilon/q_\epsilon)\), the identity
$$\ell_\epsilon=(p_\epsilon-q_\epsilon)\int_0^1[(1-t)q_\epsilon+tp_\epsilon]^{-1}dt$$
and Hölder show \(\ell_\epsilon/\epsilon^d\to D_d\) in the same fixed norms. The true forward and reverse probability laws are interchangeable by \(\Theta\); their log likelihood moments satisfy
$$
 E_P\ell_\epsilon=K\epsilon^{2d}(1+o(1)),\quad
 E_Q\ell_\epsilon=-K\epsilon^{2d}(1+o(1)),\quad
 \operatorname{Var}_{P,Q}\ell_\epsilon=2K\epsilon^{2d}(1+o(1)).
$$
(The mean is the already proved leading KL law; the variance follows from the above convergence and Hölder with density p or q.) Both third absolute centered moments are \(O(\epsilon^{3d})\): use \(L^6(\phi)\) convergence and the density \(L^2\) bound.

Take N independent movies and equal prior probability for forward/reverse. For any sequence with \(N\epsilon^{2d}\to \lambda\in(0,\infty)\), the Lyapunov triangular-array central limit theorem (ratio \(O(N^{-1/2})\)) under each hypothesis gives the exact optimal Bayesian error limit
$$
 \lim e_{N,\epsilon}=\Phi\!\left(-\sqrt{\lambda K/2}\right).
$$
No conditional independence of frames, common a,b and extra c, or latent modes is assumed within a movie. Only independent copies are used for the idealized resource statement, as in the original independent-movie Chernoff audit. If \(N\epsilon^{2d}\to0\), product KL and Pinsker give error \(\to1/2\); if \(N\epsilon^{2d}\to\infty\), Chebyshev under the true likelihood gives error \(\to0\).

For a fixed target error \(0<\delta<1/2\), let \(N_\delta(\epsilon)\) be the minimum independent-movie number achieving optimal error \(\le\delta\). Monotonicity under adding movies and the two-sided CLT sandwich yield
$$
 \boxed{\lim_{\epsilon\downarrow0} \epsilon^{2d}N_\delta(\epsilon)
     =2[\Phi^{-1}(1-\delta)]^2/K.}
$$
This keeps \(\delta\) fixed while varying detector strength, unlike the earlier Chernoff result where \(\delta\to0\) at original strength. It is a distinct operational statement, not an alternate definition of Gate D.

## 2. An explicit algebraic test achieves the same asymptotic optimum

The leading polynomial is itself antisymmetric and has exact expectation under the mathematical detector:
$$E_P D_d(Y)=\epsilon^d K,\qquad E_Q D_d(Y)=-\epsilon^d K.$$
Indeed for a pure Hermite polynomial of total degree d the Gaussian conditional expectation equals its degree-d homogeneous monomial expression at \(\epsilon U\); equivalently use orthogonality against all other likelihood coefficients. Its inner product with the forward d coefficient is half the squared difference, by reversal antisymmetry. At \(\epsilon\to0\), \(E_{P,Q}D_d^2\to2K\) and third moments remain bounded. The sign of \(\sum_{i=1}^N D_d(Y_i)\) thus achieves the **same limit** as the exact likelihood ratio. No full conditional density estimator is required when the leading signed moment tensor is known.

More generally, any fixed antisymmetric pure degree-d Hermite witness \(W\) with nonzero contrast \(\langle D_d,W\rangle\) has the identical error formula with
$$K_W=\langle D_d,W\rangle^2/(2\|W\|_2^2)\le K$$
after orienting its sign. This quantifies precisely the achievable resource cost of an explicit moment test relative to the full optimal test. Witnesses from R51 and R53 are fixed mathematical combinations of actual protected ordered moments, not trained on new records.

## 3. Actual R3 A/B consequence: two different observation resource powers on the same dynamics

R53 established actual original A degree four from the nonzero phase-quartet, while R51 established actual original B degree three from the nonzero protected cubic. True leading coefficients satisfy \(K_A>.16755,\ K_B>25.72\). Thus at any fixed error target, using the same common noise variance multiplier \(t=\epsilon^{-2}\),
$$
 N_{A,\delta}(t)\sim \frac{2[\Phi^{-1}(1-\delta)]^2}{K_A}t^4,\qquad
 N_{B,\delta}(t)\sim \frac{2[\Phi^{-1}(1-\delta)]^2}{K_B}t^3,\qquad
 \frac{N_{A,\delta}(t)}{N_{B,\delta}(t)}\sim \frac{K_B}{K_A}t\to\infty.
$$
In particular at fixed error .2, \(2[\Phi^{-1}(.8)]^2=1.4166526\ldots\). The *explicit* protected witness tests, without fitting a full movie likelihood, certify asymptotic achievable resource constants:
- A: \(\limsup t^{-4}N^{\rm witness}_{A,.2}<8.456\).
- B: \(\limsup t^{-3}N^{\rm witness}_{B,.2}<.0551\).

Both underlying trajectories and physical activity/clock are identical. These are large-noise asymptotics, not estimates of movie counts at t=1. The ratio divergence is rigorous at fixed R within the inherited actual conditional premises; its finite prefactor is not determined by the two separate lower coefficient bounds. This is an independent scientific result: observation algebra imposes different optimal resource laws for detecting the same microscopic time arrow, and the leading antisymmetric channels achieve them. It cannot stand in for the physical critical exponents \(\theta_A,\theta_B\); the latter require a genuine critical family, a real fixed-detector/physical-clock scaling law, and proof of relative operator dominance. Gate D remains OPEN.
