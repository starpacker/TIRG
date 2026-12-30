# First gate: actual thin UV shell conditional noise cannot carry the static critical feedback

Original fixed-drive zero-field M1. Pure analysis using the collaborator's established contracted-shell posterior theorem, not new trajectories, a clamped distribution, or a changed observation protocol. Gate 1 remains INCONCLUSIVE. This is an exclusion of a *source of feedback*, not of true criticality.

## 1. Actual shell posterior input and its local consequence
Use D-B02 round 2 at [6352a3c](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md), equations (1)-(4). Let H be the real paired fixed lattice-width outer shell of the ball, dimension n_H=O(R²). Low history F_L is the full actual complement path through the current time. Write x=P_H psi, mu=E[x|F_L], delta=x-mu, Y=(I-P_H)psi+mu. Thus q and Y are F_L-measurable. Do not condition on a camera or replace the dynamics. The input is the genuine thin-shell contraction <v,b'(z)v> <= -kappa||v||² for P_Hv=v. The worker's explicit upstream sufficient regime is tau>=-1, w/R<=1/25000, kappa=.05, so a fixed-width shell in the first-gate bounded mass windows falls within that stated regime eventually (not broad high bands or finite small boxes).

The cited posterior result bounds any uniformly 1-Lipschitz shell terminal observable centered by this actual history in probability L^p by C_p sqrt(2/V). In particular the physical conditional covariance operator has all fixed probability moments O(V^-1). Here is a useful consequence not using the older weaker operator estimate: point evaluation on H, on any substrip of H, and first scaled point derivative have Euclidean norm at most C sqrt(n_H). Apply the theorem to normalized real and imaginary evaluation directions. For each physical location x and fixed p,
```
||delta(x)||_{L^p(prob)} + ||D delta(x)||_{L^p(prob)}
 + ||P_strip delta(x)||_{L^p(prob)} <= C_p R^-1/2.
```
Fubini and moment monotonicity give the same R^-1/2 bound for any fixed spatial L^l and fixed probability L^p. This does not assume the posterior is Gaussian or its center is small. Actual uniform L^4 spatial norm with all fixed probability moments is part of the cited round 2 (§2); conditional Jensen transfers it to Y, and bandlimited smooth derivative Bernstein transfers it to DY. The center mu need only have bounded L² moments. All claims below rely on the stated contracted-shell input and the pinned worker theorem; they do not independently reprove its path posterior argument.

## 2. Exact q-flow correction and the static cancellation mechanism
The true zero-mode drift is b_q(psi)=-tau q-integral psi³/18+a integral |Dpsi|². Insert psi=Y+delta and take the actual conditional expectation pi=E[.|F_L]. Every linear delta term vanishes. In particular
```
pi b_q(psi) = b_q(Y)+r_L,
r_L = a*pi||Ddelta||² -(1/6) integral Y*pi(delta²)
      -(1/18) pi integral delta³.
```
For every fixed p, ||r_L||_{L^p(prob)} <= C_p/R: use Y in spatial L², delta in L4, conditional Jensen, and the point-evaluation consequences above. Also EZ(psi)-EZ(Y) = E||delta||² = O(R^-1), since Y is the conditional full-field center.

Recall m=Eq, W=q-m, S=Var q, chi=VS, Lambda=tau+EZ(psi)/6, Lambda_Y=tau+EZ(Y)/6, actual feedback B0=Lambda-1/chi=Lambda+E[W b_q(psi)]/S. Define B_Y=Lambda_Y+E[W b_q(Y)]/S, i.e. a signed ledger using the predictable shell center, not a different stationary process. Then the exact difference and bound are
```
B0-B_Y = E||delta||²/6 + E[W r_L]/S,
|B0-B_Y| <= C/R + C/(R sqrt(S)).
```
In particular, on any true critical sequence with chi/R -> infinity (equivalently R² S -> infinity), this difference tends to zero. Conventional finite-size susceptibility chi proportional to R^(2-eta) with eta<1 satisfies this condition; **variance divergence alone does not**. Hence in such a candidate the entire order-one restoring cancellation cannot be paid by the unpredictable physical outer-shell central noise. It must already occur in the predictable conditional center/remaining modes. This is an actual-model conditional reduction of the sign feedback, not a constructed critical point or a demonstration that the predictable feedback is small.

## 3. Noise-normalized conditional force variance: only one linear shell direction remains
Define the F_L-measurable shell gradient
```
v(Y)=P_H[-Y²/6+2a(-Delta)Y],
b_q(psi)=b_q(Y)+<v(Y),delta>+N(delta,Y),
N=a||Ddelta||²-(1/6) integral Y delta²-(1/18) integral delta³.
```
Its norm has all probability moments bounded uniformly: ||v|| <= ||Y||_4²/6 +2a||Y||. The cited posterior theorem gives [<v,delta>]_p=O(V^-1/2) by normalizing this history-dependent direction, using higher moments and Hölder. Crucially the centered nonlinear remainder is smaller than the physical noise scale. Fix any small eps>0. On the convex ball ||delta||_4<=R^(-1/2+eps) and low histories ||Y||_4<=R^eps, the Euclidean shell gradient of N has norm at most C R^(-1/2+2eps) (Delta is bounded on the band, P_H is an L² contraction, and ||Y delta||_2<=||Y||_4||delta||_4). Extend N using the Euclidean metric projection onto that convex ball, translated by mu, and set the extension to zero in the exceptional low-history set. The metric projection is 1-Lipschitz; the resulting extension is uniformly Lipschitz with that prefix. All exceptional events and their errors are smaller than every prescribed power by the all-order actual moments above. The same round-2 posterior theorem on the extension now yields
```
||N-pi N||_{L^2(prob)} = O(R^-2+2eps).
```
For eps<1/4, V times its variance tends to zero and the scaled cross with the linear term also tends to zero. If Sigma_pi=pi(delta delta^T) in physical psi units, then
```
V E Var_pi(b_q) = V E[v(Y)^T Sigma_pi v(Y)] + o(1).
```
By tower conditional variance, the true scalar q-conditional force D obeys
```
D=V E Var(b_q|q)
 = V E[v(Y)^T Sigma_pi v(Y)]
   + V E Var(b_q(Y)+r_L | q) + o(1).
```
This is an actual noise-normalized decomposition. The first term is a single genuine posterior linear direction, not an uncontrolled cubic variance; the second is predictable history feedback. It is NOT justified to drop r_L in the second variance from its O(R^-1) amplitude alone, which only suffices for the signed-slope result above. To prove the first gate, a strict cross-scale upper on this predictable term (or on its signed feedback instead) remains essential.

## 4. Boundary residual: conditional mean replacement also avoids outside sixth moments
Use the exact transformed all-mode boundary residual f045275. For fixed lattice k, take H with width >=|k|, and T_k the asymmetric strip projection onto p inside the ball for which k-p is outside. Its cubic boundary coefficient (apart from c/18) is integral psi³ e^(-ikx) T_k psi; the active one is integral |Dpsi|² e^(-ikx) T_k psi. Only the shell is removed under pi. The shell point-evaluation bounds hold also for T_k delta, allowing complex parts separately.

Expand psi=Y+delta and T_k psi=T_k Y+T_k delta. All terms linear in delta cancel under pi; every remaining correction has at least two delta factors. The terms with T_k Y are bounded using ||T_k Y||₂ <= ||mu||₂, actual Y in L4, delta in L8 or L6. For example integral Y delta² T_k Y is at most ||Y||₄ ||delta||₈² ||T_k Y||₂. Terms with T_k delta use its L4 or L2 bound and Y in L4; e.g. integral Y² delta T_k delta is bounded by ||Y||₄²||delta||₄||T_k delta||₄. The active term follows by the same Hölder bounds with Ddelta and DY. Conditional Jensen and probability Hölder give
```
||pi R_bd,k(psi)-R_bd,k(Y)||_{L^p(prob)} <= C_p/R.
```
No full unprojected sixth-moment upper is assumed. For any F_L-measurable test T, E[T (R_bd,k(psi)-R_bd,k(Y))] = E[T (pi R_bd,k(psi)-R_bd,k(Y))], so the low-mode signed cross is O(||T||₂/R). At fixed k with variance S_k≫R^-2, dividing by S_k makes this error vanish. This is more useful for critical *signed feedback* than bounding the unconditional boundary strip norm using mode count alone.

**Remaining exact physical gap:** the predicted shell center mu and conditional low-history force b_q(Y)+r_L may still have a relevant order-one regression in the critical variable. No bound on them follows from posterior noise concentration. No new integration, no altered ultraviolet cutoff, no opening of confirmation data. Gate 1 remains open; prioritize predictable regression and real independent xi.
