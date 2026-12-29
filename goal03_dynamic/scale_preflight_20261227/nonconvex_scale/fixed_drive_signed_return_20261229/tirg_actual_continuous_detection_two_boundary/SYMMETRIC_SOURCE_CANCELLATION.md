# Stronger continuous-witness theorem: only the sum of start and end sources matters

This materially strengthens the two-boundary criterion. Even if a and b separately have large slow-mode inverse norms, their common contribution cancels exactly when a+b=0. No reversibility of the true hidden transition P is required.

Use symmetric half-frame boundary spacing from REPORT.md: T=5h, exposures h/2,3h/2,...,9h/2, unchanged physical h=.004 and unchanged five observations per block. Stationarity makes this the original observation schedule shifted in absolute origin. Boundaries X_i are mathematical hidden state cuts, not extra camera observations; the physical path is continuous across them.

Under true forward law define f_i=w(Y_i)-H; E f_i=0, Var f_i=H-H²<=H. Let a(X_i)=E[f_i|X_i], b(X_{i+1})=E[f_i|X_{i+1}] and c=a+b. For the symmetric K=I-(P+P*)/2, B_n(c)²=<c,(K+n^-1)^-1 c>.

Define forward and backward martingale innovations on each real block:

eta_i^+=f_i-a(X_i), eta_i^-=f_i-b(X_{i+1}).

The forward chain uses the actual past, the backward chain the actual future, with their own physical filtrations; the Markov property at the boundary and independent detector noise across blocks give zero conditional means. Each sum has variance at most nH. Their algebraic sum gives the exact common-source identity

2 Σ f_i = Σ eta_i^+ + Σ eta_i^- + Σ_{i=0}^{n-1} c(X_i) + b(X_n)-b(X_0).

Both innovations may be correlated with each other; Minkowski suffices. Since ||b||≤sqrt(H), and REPORT.md proved the finite-n symmetric-resolvent bound for state sums (constant <=3),

Var_p(Σ w_i)^(1/2) <= (sqrt(n)+1) sqrt(H) + (3/2) sqrt(n) B_n(c).      (S)

Under the true reverse law, w changes sign under time reversal of each physical block. Its centered sources are a_rev=-b, b_rev=-a by symmetric boundary alignment. The same c changes sign, P and P* exchange, K is identical. Consequently the very same bound controls Var_q. There is no comparison of different hidden laws or clocks.

For the sign test the two error probabilities are each <= [(1+n^-1/2)sqrt(H)+(3/2)B_n(c)]²/(n H²). Thus if just B_n(c)²<=H xi^{o(1)} uniformly over the target n range, detection at n=H^-1 xi^{o(1)} original blocks follows. In particular c=0 gives it with a universal constant even if either original boundary negative norm diverges. For arbitrary actual P the cancellation is exact in this identity; the covariance terms are not individually estimated in absolute value.

## How to see the physical meaning of c

Let p_x and q_x be the actual conditional original block movie laws given the same full state x at the *starting boundary*, forward and reverse respectively. These use the genuine physical forward and time-reversed dynamics, not conditioned independent restarts for the detection test. Stationarity and symmetric timing yield

c(x)=E_{p_x}w-E_{q_x}w-2H.

Hence c is a **centered conditional direction-response difference**, not either individually conditioned one-block witness. The decomposition annihilates the common endpoint-prediction contribution. Under any reversible reference, for an arbitrary antisymmetric test w (even if designed elsewhere), its uncentered forward and backward sources cancel exactly; for the original active physical process the difference is not automatically small.

To make a quantitative sufficient condition: write m_x=(p_x+q_x)/2, d_x=(p_x-q_x)/(p_x+q_x). Then

c(x)+2H=2 E_{m_x}[w d_x],
|c(x)+2H|² ≤ 4 E_{m_x}[w²] E_{m_x}[d_x²].

The signed quantity is the conditional overlap with the original observed w, not the full-state path entropy. Mean of c is zero. The actual dual form to estimate is

|<c,v>| ≤ sqrt(H) xi^{o(1)} sqrt(.5 E[(v(X_T)-v(X_0))²]+n^-1||v||²)

for every v. This yields the single B_n(c) bound by the variational formula. It may be substantially cheaper than either a or b. Not enough to show ||c||₂ small without its inverse form; slow neutral modes may remain.

## Exact symmetry restriction in M1

For the actual camera, simultaneous spatial translation is represented on its complex Fourier legs by orthogonal phase rotations. Spatial inversion is represented by conjugation. The Gaussian readout commutes with both actions, and the real original stationary dynamical law does too. Thus p and q are invariant, w is invariant, a,b,c are invariant as full-state functions. The Markov operators and K commute with the orthogonal invariant-subspace projection Pi (Haar average over spatial translations and both inversions). In the dual form v can be replaced exactly by Pi v. Its energy and L² norm cannot increase because K commutes with Pi, and the overlap with c is unchanged. All nonzero total spatial momentum sectors and inversion-odd sectors therefore do not enter B_n(c). This does NOT exclude neutral composite energy-like modes or prove a critical gap.

The remaining actual M1 issue is the neutral invariant centered conditional direction-response overlap. This is a single target, rather than two separate endpoint norms; it can use the true low-history signed cancellation results and independent physical clock calibration. Still not a proof of a necessary detection lower cost; the pre-existing history-affinity requirement and actual xi,z need independent verification. No acquisitions, no protocol changes, Gate D remains OPEN.
