# First gate: remove selected critical low-observation innovation from actual predictable shell feedback

Original zero-field full fixed-drive M1. Pure proof; no new trajectories, no collaborator assignment, no change to camera or actual dynamics. The input is the previously pinned actual contracted-shell posterior theorem (D-B02 round 2, 6352a3c) and independently archived thin-shell contraction certificate. This extends 445ac156 from a center equation to an actual signed force regression comparison.

## 1. Uniform real Fourier observation coordinate bound
Use H thin paired fixed-width shell, L complement, actual low history pi. q0=2/V, x=P_H psi, mu=pi x, delta=x-mu, Y=L+mu. Prior actual posterior theorem gives all fixed spatial/probability delta and Ddelta norms O(R^-1/2); Y L4 all probability moments O(1), Sigma=pi(delta delta^T) in operator probability Lp O(V^-1).

For any normalized real Fourier basis e_j in L, |e_j| and |D e_j| are bounded uniformly. Define b_j=<e_j,b>, and v_j=P_H Db(Y)^* e_j. Linear kinetic and bare mass parts vanish after projecting to H. Explicitly
```
v_j=P_H[-e_j Y²/6-2a div(e_j DY)].
```
The norm has uniform all-order probability moment bounds from actual ||Y||4, ||DY||2, ||Delta Y||2. Thus by the cited posterior concentration theorem the linear shell term <v_j,delta> has Lp probability size O(V^-1/2), even for the history-dependent direction. The Taylor scalar remainder is
```
N_j = <e_j, -P(Y delta²)/6-P(delta³)/18+a P|Ddelta|²>.
```
On a convex shell L4 ball ||delta||4<=R^-1/2+eps and low-history cutoff ||Y||4<=R^eps, its derivative in delta has L2 norm O(R^-1/2+2eps), uniformly j: derivative-active part -2a P_H div(e_j Ddelta) is bounded by C||delta||2. As in 5495bbf extend by metric projection, use all-moment exceptional-event bounds, and apply the actual posterior Lipschitz result. Hence for eps<1/4,
```
[N_j-pi N_j]_p=O(R^-2+2eps)=o(V^-1/2)
[b_j-pi b_j]_p=O(V^-1/2), uniformly j.
```
Conditional variance Cauchy now gives
```
[||Cov_pi(x,b_j)||]_p <= [(||Sigma||op Var_pi b_j)^(1/2)]_p = O(V^-1).
```
All constants are uniform among retained low real Fourier coordinates.

For any deterministic selected set J of r observation coordinates,
```
G_J=q0^-1/2 Cov_pi(x,b_J),
[||G_J||HS]_p <= C_p sqrt(r/V).
```
This refines the full-band O(R^-1/2) HS estimate, specifically for finitely many or growing low observation subsets.

## 2. Adapted exact secant-response decomposition
Let A_L be the causal deterministic high-shell predictor solving d A_L/ds=P_H b(L+A_L) from remote past in the true observed complement history. Existence/stationary pullback and uniform moments follow from high-shell same-low contractivity and comparison to x; the worker round 2 proves this predictor. Its name here is a vector, not the high drift derivative.

The true posterior center equation is
```
d mu=P_H b(L+mu) ds + r_mean ds + G dI,
r_mean=P_H pi N,  [||r_mean||]_p=O(R^-1),
G=q0^-1/2 Cov_pi(x,P_L b).
```
Use the exact adapted secant A_s=integral_0^1 P_H Db(L+A_L+t(mu-A_L)) P_H dt. Its symmetric part is <=-kappa_H I pathwise, under the same actual thin-shell scope. Then e=mu-A_L obeys
```
de=A_s e ds+r_mean ds+G_J dI_J+G_rest dI_rest.
```
Define three auxiliary differences e_d,e_J,e_rest by the same adapted A_s, with their respective inputs and stationary pullback solutions. They sum to e exactly; no anticipative tangent integral. Apply Ito to ||e_i||^p with localization and pathwise dissipation. Drift-forced e_d has [||e_d||]_p=O(R^-1). Innovation e_J has [||e_J||]_p<=C_p sqrt(r/V) from the actual selected-G estimate. One can first solve from zero at -T and use exponential synchronous contraction with uniform moments to send T to infinity. This is an actual identity splitting history channels, not independent shell forcing or a Gaussian posterior approximation. A bound on e_rest strong enough for static feedback is still not shown.

## 3. Transfer center correction into the signed q force
Write Y=L+mu and Y_without_J=Y-e_J (or Y-e_J-e_d when removing the deterministic posterior drift error too). These are actual history-measurable comparison fields, not alternative stationary dynamics. Both have the same zero mode q as e_i lies in H. If r=O(R^(5/2)), shell L²-to-L4 cluster bound O(R^(1/4)) gives uniform probability L4 moments for Y_without_J; removing e_d costs O(R^-3/4) in L4. In fact this includes any r<=R².

The original projected zero-mode force is the function b_q(F)=-tau q-integral F³/18+a integral |DF|² at fixed q. For two such comparison fields,
```
|b_q(Y)-b_q(Y_without_J)|
 <= C (1+||Y||4²+||Y_without_J||4²)||e_J||2
```
(and the same with e_J+e_d), from the factored cubic and the bandlimited gradient L2. Therefore
```
[b_q(Y)-b_q(Y_without_J)]_2=O(sqrt(r/V)),
|E[(q-m)(b_q(Y)-b_q(Y_without_J))]| / S
 <= C sqrt(r/chi).
```
Removing the deterministic posterior drift correction also has signed cost O(1/(R sqrt(S)))=O(sqrt(R/chi)). Thus:

* For any genuine chi->infinity candidate, the **single observed q innovation channel** contributes o(1) to the predicted-center signed force regression. This is stronger than merely bounding its instantaneous quadratic cross bracket.
* Any deterministic soft observation subset with r=o(chi) and r=O(R^(5/2)) is likewise negligible, even if these observations are strongly correlated. For conventional chi~R^(2-eta), one may choose growing low index band |j|<=R^gamma, 3 gamma<2-eta.
* The deterministic posterior drift correction is negligible if chi/R->infinity, consistent with the previous shell central-noise correction.

This leaves the deterministic actual low-history predictor A_L and the remaining observation innovation contribution. The latter includes bulk complement coordinates; summing the selected-coordinate estimate over all O(V) observers would not prove negligibility. The existing full-band HS bound O(R^-1/2) yields only O(R/sqrt(chi)) for the center-force slope and does not close the critical window. A direct signed estimate or cross-history covariance cancellation is required.

No new trajectory, no change of original protocol. None of this proves the existence or exclusion of original criticality; Gate D remains open.
