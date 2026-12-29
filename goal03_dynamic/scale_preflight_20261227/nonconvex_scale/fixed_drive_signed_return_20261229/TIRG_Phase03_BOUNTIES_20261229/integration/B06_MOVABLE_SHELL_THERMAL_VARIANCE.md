# B06/B02 interface: movable thin-shell contribution to thermal feedback is negligible under an explicit uniform concentration input

This is a conditional refinement for the new exact thermal B0 ledger. It isolates an actual thin-shell conditional variance component which does not need to be estimated at full broad-high order. It does not pay the fixed physical outer boundary or the variance of different low-history means. No new observations.

Use physical scaled psi, V=R³, and true same-sign stationary law. Let P_j be disjoint fixed-width conjugate shells lying in one outer annulus of proportional width with the upstream true contraction margin and rank O(R²). Suppose the B02/Agent3 true directional concentration estimate (dd2680c mean/tilt.md (31)) holds with uniform constants on these P_j:
for each specified low-history measurable 1-Lipschitz test of its actual endpoint,
P(|F-E[F|L_j]|>C_A R^-3/2 log(eR))<=e^-A log²(eR).
This was proved for the original outer thin shell with its stated contraction hypotheses. Using it for all disjoint interior-near-boundary shells requires verifying the same proof's uniform applicability there (same fixed-thickness geometry and contraction); that extension is an explicit input here, not an assumed theorem for broad high bands. Let L_j denote true continuous history of the complementary modes. q is known in each such history.

Write x=P_j eta, m_j=E[x|L_j], delta=x-m_j, L=(I-P_j)eta, eta_m=L+m_j. Actual radial moments and four-norm moments hold by original stationary energy proof. Under the displayed concentration, normalized point evaluations on the shell have norm <=C R, so a polynomial-size fine spatial net and bandlimited Bernstein give ||delta||_infty <= C_A R^-1/2 log(eR) with superpolynomially small exception. The same conditional estimate gives for any low-history measurable vector v, with all fixed moments at most polynomial,
E|v·delta|² <= C R^-3 log²(eR) E||v||² + O(R^-infinity).
Normalize v, apply the actual direction tail, split the exceptional set using fixed moments. No independence of v and delta is claimed.

## 1. Actual shell gradients of the thermal and active terms

J=q A/6+C/18, G=∫|D eta|². Their physical gradient along shell x at conditional mean is

v_J=(q/3)m_j+(1/6)P_j eta_m²,
v_G=-2D² m_j.

For J the exact remainder after the above linear term is
q||delta||²/6+∫eta_m delta²/6+∫delta³/18.
For G the remainder is ∫|D delta|². On the convex bandlimited set ||delta||_infty<=L_R=C_A R^-1/2 log(eR), the J remainder is Lipschitz with constant <=C(1+|q|+||eta_m||) L_R; its derivative in the shell is bounded by multiplying eta_m and q with bounded delta. For the G remainder one may additionally impose ||delta||₂<=L_R (already follows in unit volume); D² has operator norm<=1 in scaled coordinates, making its derivative <=2L_R. Project onto these convex sets before applying the true concentration theorem; projection is 1-Lipschitz in the physical real-shell norm. The discarded actual rare-tail terms have negligible fixed moments by the true polynomial bounds. Normalizing by the low-history measurable Lipschitz constant and using the same tail split shows that the centered remainder variance is O(R^-4 log^C R) after averaging over true histories (radial moments of q,eta_m bounded). It follows that for T=J,G or J-aG/2,

E Var(T|L_j) <= C R^-3 log² R E||v_T||² + C R^-4 log^C R.    (1)

These are true unweighted stationary conditional variances, not an artificial hidden Gibbs comparison. They directly enter the shell-centered pieces of the exact B0 thermal-active split when the conditioning is L_j.

## 2. Pigeonhole in a verified contracting annulus

For a family of N_R~R disjoint fixed-width shells inside an actually verified common contraction annulus, ordinary Parseval and stationary moments give

sum_j E[q²||P_j eta||² + ||P_j eta||² + ||P_j eta²||²] <= C.

Here q² times shell power is controlled by q²||eta||² (finite moments), and the last term is bounded by E||eta||_4^4. Conditional Jensen transfers the first two to m_j because q is in L_j. Also
P_j eta_m² = P_j eta² - P_j(2 eta_m delta+delta²),
whose squared difference in expectation is O(log² R/R) uniformly by the actual delta sup estimate and radial moments. Hence
sum_j E||v_J||²+E||v_G||² <= C log² R,
and there exists a deterministic shell j_R with joint E||v_J||²+E||v_G||²<=C log² R/R. This shell selection uses only mathematical stationary expectations and does not change a physical detector or projector. It is not a claim about the fixed physical outermost shell.

Applying (1) to this shell yields

V E Var(J|L_jR) + V E Var(G|L_jR) + V E Var(J-aG/2|L_jR)
 <= C log^C R / R.

The mixed active covariance has the same small scale by Cauchy. Thus the residual thermal+active variance contribution of a suitably chosen *movable analytical thin shell*, under the uniform contraction/concentration input, cannot on its own supply an order-one recovery cancellation. For all such shells summed, the bound is only polylog, not small. This is compatible with a genuine broad-band/high-low collective contribution; it does not show that the physical sharp UV boundary can be discarded.

## 3. Exact between-history term remains

For original B06 zero-mode conditioning, q is contained in L_j, hence
E Var(J|q)=E Var(J|L_j)+E Var(E[J|L_j]|q),
and similarly for G and the signed combination/covariance. The new bound pays the first term on the chosen shell; the second can still be order one after multiplying V and is precisely the true cross-history conditional-mean feedback. These terms for different j cannot be simply added or treated as independent because their low histories differ. Actual fixed outer boundary, broad-high current and conditional score correction remain distinct B04/B06 debts.

No claim of actual critical mass window, no new physical acquisitions, no Gate D pass.
