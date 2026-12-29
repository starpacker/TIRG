# B06: actual induced critical-field transversality test, distinct from mean matching

The question is whether the original zero external field and fixed active coefficient can access a genuinely diverging physical correlation length. A positive finite mean/source alone does not answer it: a nonsymmetric critical endpoint can occur at shifted order parameter. This note identifies the correct *near-passive critical field derivative* and a precise conditional no-zero-field theorem. No changes to the physical protocol or new field experiments.

## True finite-box score derivative at passive reference

Use the worker's scaled positive/negative active amplitude a (in b=-grad U+a B, B=Pi|Dpsi|²), physical V=R³, passive a=0,H=0 and actual passive Gibbs rho_0 proportional to exp(-V U). For this paragraph q is the zero-mode coordinate, nonzero field eta. Consider a as a mathematical parameter derivative, not changing the allowed original target. At each finite box where true stationary density is differentiable in a at 0, put s=partial_a log rho_a|0 (mean-zero passive score). Differentiating the true stationary equation and detailed balance gives

L_0 s = rho_0^-1 div(rho_0 B) = div B - V B·grad U = -V B·grad U,

because the actual sharp-projected active gradient-square vector has zero full-coordinate divergence (sum of squared real Fourier basis constant). Same original retained modes, not a replacement gradient flow. This is the ordinary true passive stationary Poisson response, requiring its actual finite-box solution/score domain.

Write actual marginal effective force f(q;tau,H,a)=E_a[b_0|q]=(1/V) partial_q log rho_{0,a}(q), not mean drift at some guessed q. At q=0 the passive low drift is simply -C/18, C=∫eta³, whereas partial_a b_0=G=∫|D eta|². Differentiating its actual conditional expectation gives the exact induced uniform force coefficient

F_a(tau) := partial_a f(0;tau,0,a)|0
 = E_0[G|q=0] - (1/18) Cov_0(C,s|q=0)
 = (1/V) partial_q E_0[s|q] evaluated at q=0.                (1)

The equalities require true conditional differentiability at q=0 (or an independently justified weak small-window limit). The second term is the actual hidden cubic score response, not generally zero under passive parity: both C and s are odd at the q=0 slice, so their covariance is symmetry-allowed. A global L² score radius does not automatically bound a conditional slice. This is exactly the compensation that must be priced to prove the field shift. The first active term alone is positive, but its positivity does not prove F_a>0. A frozen-q passive Gaussian comparator would remove the cubic term and is not the actual proof.

A useful finite-window version: for true passive low q and any frozen compact test h(q), the conditional derivative at a=0 obeys
partial_a f(q)=E_0[G|q]+Cov_0(-tau q-q A/6-q³/18-C/18,s|q).
Low-known terms cancel inside covariance, leaving -q Cov(A,s|q)/6-Cov(C,s|q)/18. Integrated symmetric small q windows can test this exact identity without assuming a pointwise conditional density bound. Convergence to the q=0 coefficient with uniform critical control must be established separately.

This is not the same as matching the mean with an effective H slope computed from partial_a E q / Var q. The latter is a finite-volume mean-response field, and need not equal the effective critical force derivative in (1). Keep the original independent conjugate-field calibration path distinct.

## Conditional critical-endpoint transversality

Suppose an actual limiting effective-force family f(q;tau,H,a) near a passive symmetry point exists, is sufficiently differentiable, and its passive endpoint at (q=0,tau=tau_c,H=0,a=0) satisfies

f=f_q=f_qq=0,  f_{q tau} !=0,  f_qqq !=0.

These are **Landau-type regular limiting-force hypotheses**, not assumed for the interacting non-mean-field critical limit. At passive a=0 the Gibbs uniform field modifies the true q marginal by exp(V H q), so f(q;tau,H,0)=f(q;tau,0,0)+H exactly. Thus f_H=1, f_qH=f_qqH=0. Passive sign symmetry gives f(0;tau,0,0)=f_qq(0;tau,0,0)=0 for all tau, so f_tau=f_qqtau=0 at q=H=a=0. The Jacobian of (f,f_q,f_qq) in (H,tau,q) is then diagonal with entries (1,f_qtau,f_qqq), invertible. By implicit function theorem the nearby critical endpoint curve is unique and

H_c'(0)=-F_a(tau_c),
tau_c'(0)=-f_qa/f_qtau=0,
q_c'(0)=-f_qqa/f_qqq.

Here f_qa=0 by the actual involution (q,H,a)->(-q,-H,-a), under which f changes sign (f_a is even in q at H=a=0). Thus if actual F_a(tau_c) !=0 and the regularity/uniqueness holds, the nearby critical endpoint at small nonzero a lies at **nonzero H**, and the original zero-H slice cannot reach it by tuning tau alone, even allowing shifted critical magnetization. Proving merely B=a EG>0 or finite actual mean positive is not enough; one must establish the actual signed covariance in (1) and control the remainder up to the fixed original a=9*.02 sqrt(3), not only an infinitesimal derivative.

If the limiting true marginal effective force is singular or flattens to higher order (as in the non-mean-field scenario in B06_CRITICAL_ENDPOINT_FLATTENING.md, which may make f_qqq=0), the displayed Jacobian fails; do not invoke this IFT. A replacement would need independently defined physical thermal and magnetic scaling fields plus transversality of the latter under active forcing. The equation (1) still identifies a finite-box microscopic coefficient, but additional RG control is required to relate it to the limiting relevant field.

This gives a focused mathematical target for the current B06 owner: prove actual conditional passive cubic-score overlap is sufficiently small or calculate its signed cancellation, then determine whether the real critical-field derivative and fixed-drive range can be certified. A vanishing derivative itself would not prove H_c(a)=0 at nonzero a; higher odd terms remain. No new physical acquisition, no alteration of zero field, no use of confirmation. Gate D OPEN.
