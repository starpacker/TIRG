# R82 — 备选精确 Gibbs 非平衡模型的真实全路径 EPR 可化为静态二／四阶矩

2026-12-31 11:13 Shanghai. Analytic backup for discussion only, distinct from original active M1. No Phase04, no model execution or new acquisition. Original Gate D OPEN.

For the R80 nonlinear skew-drive candidate, all state variables are physical even variables, the nonconservative force/drive is held fixed under time reversal, and diffusion D represents a thermal overdamped bath. In that specified convention the stationary full-path KL rate is the conventional \(D^{-1}E_\rho\|j\|^2>0\). If a future implementation instead interprets a skew parameter as time-reversal odd, the physical reverse must be redefined; the following calculation concerns the fixed-drive all-even convention.

## 1. Exact invariant-score contraction

Use the real skew operator \(Q(X)\) from R80: \(Q_Xv=P(\nabla X\cdot\nabla v+\tfrac12\Delta X\,v)\), linear in X. Let \(F_i=(Q_{ij})_j\) denote its row-vector field and \(\delta_\rho F_i=\nabla\cdot F_i+F_i\cdot s\) with \(s=\nabla\log\rho=-\nabla U/D\). The actual current is \(j_i=D\lambda\delta_\rho F_i\). The weighted integration by parts identity is
$$
 E_\rho[(\delta_\rho F_i)^2]
 = E_\rho\!\left[\sum_{jk}(\partial_k F_{ij})(\partial_j F_{ik})\right]
 +D^{-1}E_\rho[F_i^T(\nabla^2U)F_i].
$$
Proof: \(E (\delta_\rho F)^2=-E F\cdot\nabla(\delta_\rho F)\), expand mixed derivatives, integrate the score term once, cancel the second derivative of F. The quartic confining finite-volume Gibbs density and polynomial fields pay the boundary terms. No reversible approximation of path dynamics is used here.

Hence the **exact full stationary path EPR** is
$$
 \boxed{\Sigma_R
 =D\lambda^2 C_Q+\lambda^2 E_\rho\operatorname{Tr}[Q(\nabla^2U)Q^T]},
 \qquad C_Q=\sum_{ijk}(\partial_k Q_{ij})(\partial_j Q_{ik}).
$$
The first term is a deterministic geometric constant (Q is linear), not assumed individually positive. In the candidate with \(U=9\langle X,KX\rangle/2+\tau\|X\|^2/2+\int X^4/72\),
$$\nabla^2 U=9K+\tau I+PM_{X^2}P/6.$$
Thus the true stationary EPR in the declared convention is exactly a deterministic constant plus known quadratic and quartic **equal-time Gibbs** polynomial expectations, including the physical UV projector. No path density reconstruction or conditional hidden score is necessary for this full EPR. Positivity follows from its original current square and the nonzero current theorem, not from dropping an inconvenient term in this expression.

## 2. What is and is not gained

If this distinct model were selected with a true independently established passive critical manifold, the full dissipation side of the original physics question could be evaluated using controlled static moments across critical scales; the observable KL side retains nontrivial projection and physical time dependence. Analytic decomposition into deterministic, quadratic and quartic terms helps specify two independent background checks, but does **not** yet isolate a singular exponent or establish its sign. At fixed positive drive λ, microscopic UV terms can be large and invariant-density preservation does not imply dynamic universality. A signed higher-order static singular amplitude, independent z and physical camera-time scaling still need proof. R80/81 give exact finite-volume no-arrow and restored-arrow mechanisms in this candidate only. In particular this model is not secretly substituted for the experimentally specified original M1, and the original non-Gibbs R3 \(I_A<I_B\) conditional result remains independent.

We also verified the R81 high-positive-mass quartic restoration contraction by exhaustive Gaussian pair counting at R3,4,5,6: the derivative of the first leg contributes 0; the second leg has precisely the two nonzero pairings +2 and −12, total −10 in units of \((D/\tau)^2/R^2\). This check is arithmetic and no new simulation.

The candidate is a possible research-continuity choice if the separate calibrated original M1 path remains too expensive. Its general Gibbs-preserving current recipe is known; its promise is the combination of true interacting physical field geometry, exact observer selection, local quadratic recovery, and an exact static formula for the full EPR. It still must earn its headline through two finite nonzero physical critical exponents and independent validation, never via a renamed gate.
