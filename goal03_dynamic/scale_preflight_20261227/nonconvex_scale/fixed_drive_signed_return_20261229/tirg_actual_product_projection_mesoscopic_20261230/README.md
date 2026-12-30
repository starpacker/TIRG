# First gate: deepest-window complete signed high return, and actual conditional mesoscopic-shell concentration

2026-12-30. Original continuous zero-external-field fixed-drive M1. Two independent analytical extensions of 826822c. All proofs below refer to the actual full stationary background. No new physical integration, no confirmation opening, no collaborator task. The distinction between prescribed-complement response and actual conditional feedback is preserved.

## 1. Sharper complete signed response by exact product decomposition

Use the notation and hypotheses of 826822c Sec.2: joint responding full active high union H of physical radii >=beta, B=fP_H psi²/6, D_a=2afP_H Kpsi, chi=T_full*(B-D_a), v=f-chi, X=C^1/2 chi, x=||X||, P0=||psi v||², Q0=||vDpsi||², M0=Lambda-B_dir, e=M0-tau=<f psi²,v>/6. Here all norms include time and expectation, f is the normalized bounded modulation of the regular slow candidate, z=E f² integral psi², G=E f² integral |Dpsi|², G2=E f² integral (Delta psi)², Y=Q_weight-z². Set d=9+tau/beta², delta²=(1-beta²)/d. Recall exact energy identities from that proof and complete square of the (I-K) term:
    e=P0/6+x²+d0+2a<vDpsi,Dchi>,
    (1-6a² delta²) Q0 <= ||D(psi v)||²-P0+6e.
Previously the second line used only the radius-2 upper 4P0. That loses precisely the important projection onto f psi.

In the joint spatial/time/probability Hilbert space decompose
    psi v = alpha f psi + xi,
    alpha = 6e/z, <xi,f psi>=0, r²=||xi||²=P0-36e²/z.
This is an exact projection, no model or spectrum approximation. Since K f psi belongs to the original ball, its orthogonal residual has norm sigma=sqrt(G2-G²/z). The support of xi is inside radius 2. Thus
    ||D(psi v)||² <= alpha² G+2 alpha sigma r+4r²
for e>=0. The prior Young inequality in 826822c already proves e>0. It follows that
    (1-6a²delta²) Q0 <= 6e-alpha²(z-G)+2alpha sigma r+3r².
For any eta>0 this upper is <= 6e-alpha² R_eta+(3+eta)r²,
    R_eta=z-G-sigma²/eta.
Use e energy, ||Dchi||<=x/sqrt(d), and set b2=4a²/[d-6a²(1-beta²)]. For any 0<theta<1, put c=b2/(4theta). Another Young bound, provided c(3+eta)<=1/6, removes the residual r² with nonnegative coefficient:
    (1-theta)x² <= (1+6c)e-(6/z+36c R_eta/z²)e².
This is a full active-response inequality, not an estimate of only conservative or only active output. Also exact source Cauchy yields x² >= (9beta²+tau)(z-6e)^2/Y when z-6e>=0.

For actual regular weighted slow slices the gradient stationary identity of 76dc6cc also transfers. Indeed F=integral |Dpsi|² and LF have uniform fixed moments by cutoff, since integral psi²|Dpsi|² <= ||psi||_4²||Dpsi||_4² and ||Dpsi||_4<=C||psi||_4 (smooth larger-ball multiplier), and the active gradient term has the same uniform polynomial moment bound. Hence the adapted fixed-time argument of 272f6906 applies, giving G2<.346971 at tau>=-.234, together with the actual earlier G,z,Y,lambda,mean and score projection bounds. No unweighted-to-weighted assumption is hidden.

To exclude M0<=epsilon, e<=th+epsilon where th is the upward magnitude of negative tau on each rectangle. For upper b2 and positive c use the exact necessary inequality
    A(zlo-6e)^2/e + B e <= 1+6c,
    A=(1-theta)(9beta²-th)/Yhi,
    B>=6/zhi+36c Rlo/(zhi² if Rlo>=0 else zlo²).
Here Rlo can be sharpened without independently maximizing G and sigma²: since sigma²<=G2cap-G²/zhi,
    Rlo=zlo-G2cap/eta-max_{g_floor<=G<=Gcap}(G-G²/(eta zhi)).
The maximum of the elementary concave quadratic is the clipped eta*zhi/2. An upper c is valid from Young with the actual nonnegative squared source replaced by its upper coefficient.

The exact scalar minimum on 0<e<=emax is at the endpoint or at the root of the derivative. Also the simultaneous actual Lambda>=ell and M0<=epsilon imply z-6e=6(Lambda-M0)>=6(ell-epsilon), so the minimum with this constant replacing zlo-6e is a second independent necessary lower bound. Outward rational roots and a fixed finite grid of eta,theta suffice. Floating arithmetic merely ranks choices inside each deterministic rectangle; the selected four choices are recomputed with Fraction-only checks, and the reported exact minimum is over ALL 7400 eligible boxes. No sampled or fitted threshold.

## 2. Numerical certificate for the hardest original mass window

product_fast.py, product_tight.py, product_linked.py and respective outputs reproduce the improvement. Main product_linked.py uses both the coupled G,sigma² upper and Lambda linkage. Original tau>=-.234, ell=.095, epsilon=.002:
| high union cutoff beta | exact contradiction gap (rounded down) |
|---|---:|
| .65 | negative |
| .675 | negative |
| .70 | negative |
| .725 | negative |
| .75 | > .002895 |
| .775 | > .033003 |
| .80 | > .074776 |
All negative results preserved. Thus the **full active and conservative direct return** for H>=.75 cannot fully cancel restoring in the deepest currently authorized original mass window; it retains a strict eventual margin >.002 under the same regular weighted-slice and prescribed-complement definition. The earlier simple full-actuated estimate failed even beta=1 for this window, so the product projection is materially useful. Across the shallower windows use the stronger lower radii already verified in 826822c. This still is not a statement about the actual total stationary conditional feedback B0, which includes genuine low histories.

## 3. Actual low-history conditional concentration for a growing-width mesoscopic shell

We now extend the existing audited D-B02 ROUND2 theorem (6352a3c reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md) from fixed integer width to w=O(R^alpha), any 0<=alpha<=1/16, at radial lower bound beta>=.19. The physical field/background, full complement observation and actual continuous history are unchanged. It is an analytical extension of that proof, not an assumption of independent conditional high noise. Let shell S have lower physical radius beta and upper radius at most beta+w/R, within original cutoff. Rank n=O(R² w). q0=2/V. For every bounded-below normalization of an actual low-history-measurable scalar F which is 1-Lipschitz in the shell state (subtract F(L,0)), the conclusion remains
    [F-E(F|actual complete complement history)]_p <= C_p sqrt(q0), all fixed p.
The constants can depend on fixed alpha,beta and mass window, not R. We do not claim the sharp coefficient (23) of ROUND2, which used Euclidean pointwise contraction, nor a whole fixed-fraction high-union posterior statement.

### 3a. All changed deterministic estimates, including the common metric

Use exact metric M=(I-.24K)^-1 and secant theorem from 826822c. Its contraction and predictor Ito estimate are global for the shell: actual path difference from a causal deterministic complement predictor is O_p(sqrt(q0 n))=O_p(R^-1/2 w^1/2). At the auxiliary grid nodes this gives the same superpolynomially good event as ROUND2 Sec.3, but max ||difference|| <= 2R^-1/2 w^1/2 R^epsilon, epsilon=.01. The auxiliary mesh h=O(R^-64), past T=A log R, cutoffs, stopped Girsanov likelihood and whole-trajectory polynomial moment proof there are unchanged; n<=O(R³). Only the estimates involving shell width change.

Geometric convolution bound in ROUND2 Sec.2 generalizes directly: in each of the six same-axis-sign sets the sum-frequency magnitude >=cR; thickened lattice intersection of two width w+O(1) shells has volume O(R(w+1)^2) from the two-radius Jacobian. Thus
    ||v||_4+||Dv||_4 <= C R^1/4 w^1/2 ||v||,
    ||v||_infty+||Dv||_infty <= C R w^1/2 ||v||,
taking w>=1. The common metric is close to scalar on this shell: M=m_beta I+E with ||E||_op<=C w/R. For any good path endpoints y,z and segment psi_u and shell difference d, their full L4 norms are <=R^epsilon by the actual moments. Hence
    ||psi_u E d||_2 <= C R^(-3/4+epsilon) w^(3/2)||d|| = o(1)||d||.
Therefore the exact retained quartic ||psi_u M d||² from 826822c controls a fixed positive multiple of ||psi_u d||² minus o(1)||d||². Averaging the segment controls ||yd||²+||zd||² by the same elementary segment inequality used in ROUND2. On the two-path good set this yields the analogue of its (6) in the M metric, with uniform positive constants and the original unweighted retained spatial product. For a pair of Euler grid paths given the same low history, use M in the discrete energy proof of (13), not in the action gradient. Norm equivalence and h R^10=o(1) absorb the grid errors exactly as there. Residual energy E0 and E still use the original Euclidean norms so the posterior action identity (16) is literally unchanged. The drift estimate in (14) gains only w^1/2:
    sum h w_j ||dot d_j||² <= C R^(1/2+2epsilon) w E.
Thus the total variation and endpoint sum (15) are <=C(ell^-1+R^(1/4+epsilon) w^1/2)E.

### 3b. Changed noise and action scales

The ROUND2 unconditioned matrix martingale calculation (11) now has variance modulus C R^(-1/2+2epsilon) w²: q0 n times the L4 bound squared. Its uniform prefix operator cap becomes C sqrt(ell) R^(-1/4+2epsilon) w. For the trilinear Gaussian, the increment standard deviation in spatial sup metric is <=C sqrt(ell) R^-1 w rho (two L4 factors), and the covering log size is <=C+C R² w log(2R)/rho² by the same Gaussian translation argument with the new evaluation bound. Chaining gives C sqrt(ell) w^(3/2) R^epsilon (logs absorbed), with the same superpolynomial good probability. In the action difference that trilinear term pays the actual common-complement difference R^-1/2 w^1/2 R^epsilon. Choose ell ~ R^-1/4 w^-1/2, rounded to mesh nodes. Hence the analogue of (17) is bounded by
    C [R^(-1/8+3epsilon) w^(5/4) + R^(-3/8+3epsilon) w^(9/4)] E = o(E).
At alpha=1/16 and epsilon=.01 these exponents are -.016875 and -.204375, respectively. First-grid endpoint correction is still superpolynomially small by increasing past length constant. Therefore the same endpoint lower (18) for the actual posterior action pair follows with a positive constant. No conditional martingale inequality used.

### 3c. Actual conditional law and scope

The remaining steps of ROUND2 are purely its original finite-mesh Bayes posterior formula, synchronous auxiliary Langevin coupling with tilted endpoint Lipschitz scalar, superpolynomial bad-set bounds for each marginal, and stopped likelihood transfer to the original continuous actual history. These use only the endpoint inequality (18), polynomial moment/cutoff bounds, q0=2/V and rank polynomial; none require fixed width or the old Euclidean metric. So those steps apply here with the verified replacements above. The endpoint action bound is for the Euclidean displacement, as required for their synchronized noise cancellation. The conclusion holds for the original actual posterior, not a clamped path law.

Consequently actual posterior covariance operator is O_p(q0). The shell conditional-noise spatial field has fixed-p evaluation bound O(R^-1/2 w^1/2), with spatial supremum extra R^o(1) by grid union as in ROUND2. For each such selected shell the hidden nonlinear mean replacement error remains O_p(R^-1 w) by the same quadratic/cubic expansion of 5495bbf. Its normalized q regression fee is O(R^(1/2) w/sqrt(chi)) and vanishes when chi/R^(1+2alpha)->infinity. This extends actual noise exclusion to growing-width shells, not the entire high block: summing all shell conditional means or innovations as independent is still invalid. True predictable bulk low-history response and low critical region are the outstanding physical debt.

## 4. Decision

Deepest-window direct full active return is now bounded for beta>=.75, and the true conditional shell concentration theorem extends to mesoscopic width up to R^1/16. Neither is a proof that the entire original model cannot or can reach a critical point. Actual endogenous low-history feedback, remaining lower modes, and critical physical-time/exponent conditions are still missing. Gate D OPEN. No extra physical integration, confirmation access, or collaborator action.
