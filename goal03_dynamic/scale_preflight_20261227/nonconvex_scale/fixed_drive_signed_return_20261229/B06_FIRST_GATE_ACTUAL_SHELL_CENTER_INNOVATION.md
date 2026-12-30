# Actual thin-shell conditional center equation and its direct innovation scale

Continues 5495bbf, with exactly the same contracted thin-shell posterior input from D-B02 round 2 at 6352a3c. No new physical trajectories. Original gate remains open.

Let x=P_H psi, L=P_L psi, F_L actual full low history, pi conditional expectation, mu=pi x, delta=x-mu, Y=L+mu. Physical noise variance q0=2/V (denote q=spatial zero mode separately). Previous proof gives uniform fixed-probability/spatial L^p norms of delta,Ddelta of order R^-1/2, actual Y L4 moments bounded, and Sigma=pi(delta delta^T) has probability operator norms O(V^-1). All these statements are conditional-history results averaged under the actual stationary law, not a pointwise uniform posterior assumption.

The actual Taylor formula at Y is
```
b(Y+delta)=b(Y)+Db(Y)delta+N,
N= -P(Y delta²)/6 - P(delta³)/18+a P(|Ddelta|²).
```
By Holder with Y L4 and delta L8, L6 and Ddelta L4, [||N||₂]_p <= C_p/R, so pi b=b(Y)+pi N. Exact filtering dynamics of the predicted center under the actual low observation are
```
d mu = P_H b(Y) ds + P_H(pi N) ds + C_HL dI /sqrt(q0),
C_HL = pi[delta (P_L b- pi P_L b)^T],
dL = pi(P_L b) ds + sqrt(q0) dI.
```
Here I is the true low-filtration innovation Brownian motion, not the original low Brownian motion conditionally independent of high history.

With B=P_L Db(Y)P_H, C_HL=Sigma B^T+C_N, C_N=pi[delta (P_L N-pi P_L N)^T]. For an orthonormal thin-shell basis, the sum of basis squares is n_H, and the sum of derivative dyadics is bounded by C n_H. The explicit drift derivative then gives pointwise ||B||_HS² <= C n_H(1+integral Y⁴+integral |DY|²), using projection contraction and directional pair bounds. Hence all fixed probability moments of ||B||_HS are O(R). For any conditional cross-covariance C=pi[delta Z^T], columnwise Cauchy yields ||C||_HS² <= ||Sigma||_op pi||Z||². Therefore
```
[||Sigma B^T||_HS]_p = O(R/V)=O(R^-2),
[||C_N||_HS]_p = O(V^-1/2 R^-1)=O(R^-5/2),
[||C_HL/sqrt(q0)||_HS]_p = O(R^-1/2).
```
The nonlinear part of the innovation is O(R^-1). Thus the actual predicted shell center is governed by the deterministic contracted high-shell drift driven by actual low history, an all-mode L2 mean correction O(R^-1), and an explicitly small innovation coefficient. This is an equation for the **true conditional center**, not a Gaussian clamped proxy.

A sharper scalar relation concerns the zero mode q. The exact instantaneous predictable quadratic covariation is
```
d[mu,q]/ds=C_HL e_0,
B^T e_0=v(Y)=P_H[-Y²/6+2a(-Delta)Y].
```
This vector v has bounded all-order probability L² norms. The nonlinear q remainder N_q after conditional centering obeys the posterior Lipschitz extension estimate O(R^-2+eps) in each fixed probability L^p (proof in 5495bbf uses p=2 but the quoted posterior theorem applies verbatim to any fixed p). Thus
```
[||C_HL e_0||]_p = O(V^-1) + O(V^-1/2 R^-2+eps)=O(V^-1).
```
Dividing by a critical zero-mode variance S with VS->infinity makes this *direct* innovation cross negligible. This does not make historical mean response negligible; it only eliminates an additional possible source of the order-one static feedback. In particular, integrating the random tangent propagator against innovation by pretending it were deterministic/adapted at its earlier end would not be justified.

Next proof debt is now specific: the deterministic predicted high center response along actual low histories and its contribution to E[W b_q(Y)]/S, not high shell posterior noise. One may not infer it from high-shell contraction alone; the low history itself may be critical. No claim of Gate D pass.
