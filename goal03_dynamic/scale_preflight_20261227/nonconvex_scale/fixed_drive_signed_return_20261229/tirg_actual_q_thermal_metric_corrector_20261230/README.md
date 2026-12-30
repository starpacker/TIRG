# First-gate proof attempt: exact thermal quadratic corrector for the true zero-mode adjoint, and its pointwise obstruction

**Analytic result / falsified simple contraction strategy, not original M1 no-go or Gate D PASS.** Same fixed physical drive, zero field, Galerkin mask; no physical integrations, no confirmation, no collaborators. Motivation: 7060542 reduced the remaining gradient debt to the actual low band, but the high common metric leaves the low eigenvalues with growth up to .234. Test a field-dependent metric exploiting the actual UV noise injection rather than another constant-metric estimate. The calculation identifies exactly the nonlinear term a successful correction must control; a family of retained fields proves a tempting uniform pointwise thermal-curvature argument false.

## 1. Exact original zero-coordinate of the backward gradient

Let P_t be the actual full stationary backward semigroup and g_t=grad P_t F for a fixed smooth scalar F (center if desired). Its equation is partial_t g=L g+Db^*g. Decompose g=l e0+v, e0 normalized constant mode. Let Z_field=||psi||², Lambda(psi)=tau+Z_field/6, a=.18 sqrt(3). Since the physical active gradient forcing does not depend on a constant addition to psi, Db e0=-tau e0-P psi²/6. Consequently the exact scalar backward q-gradient is
partial_t l=L l-Lambda(psi) l - (1/6)<P_nonzero psi²,v>.
In this particular adjoint equation the direct coupling from all nonzero gradients is purely the conservative cubic derivative; there is no independent active-input term. This does NOT say the active contribution to the actual forward q-force return is zero, since v itself evolves under the complete active adjoint. No hidden state is clamped.

The common constant metric alone allows Lambda(psi)<0 at some configurations. The actual weighted regular-critical slices of 272f give Lambda>=.095 in mean, not pointwise and not for arbitrary state-dependent gradient weights.

## 2. True ultraviolet thermal corrector, computed exactly

Use K=-Delta, eigenvalues |p/R|²<=1, noise q0=2/V, V=R³. Choose high field P_H all physical kappa>=beta=.19. Define a nonnegative field corrector
R_H(psi)=<psi_H,K_H^-1 psi_H>/18, psi_H=P_H psi,
w=1+epsilon R_H.
This is a different use of the already certified high union; R_H is not a response approximation. Its exact actual generator follows directly by finite-dimensional Ito:
L R_H = -Z_H-2tau R_H
       -(1/162)<K_H^-1 psi_H,psi³>
       +(a/9)<K_H^-1 psi_H, |Dpsi|²>+C_H,
Z_H=||psi_H||²,
C_H=(1/(9 V)) Tr_H K_H^-1.
Galerkin projections in the last two products can be omitted inside the pairing, since K_H^-1 psi_H belongs to H. The thermal term is positive, explicitly geometric, and not a Gaussian replacement of the original stationary field.

For all sufficiently large R (e.g. R>=100000), cover retained high Fourier cells:
C_H >= int_(beta+2/R)^(1-2/R) (4pi/9) r²/(r+2/R)² dr >1.12.
Indeed on this annulus the cell center norm is at most r+2/R and at least beta. The radius interval width >=.80996, r²/(r+2/R)²>= (.19/.19002)², pi>3.14159. The integral times this constant lower bound exceeds 1.12. Its asymptotic geometric value is 4pi(1-beta)/9~1.13097, not an empirically fitted thermal mass.

The exact generator-gradient computation under the actual stationary law is
d/dt E[w l²]
= E[( -2 w Lambda-Lw) l²]
  -q0 E[w||grad l||²+2l <grad w,grad l>]
  -(1/3) E[w l <P_nonzero psi²,v>].
This follows from applying stationarity to L(w l²) and not from detailed balance. In particular the sign of Lw is MINUS. Complete the configuration-gradient square:
-q0[w||grad l||²+2l <grad w,grad l>] <= q0 l² ||grad w||²/w.
Because grad R_H=K_H^-1 psi_H/9, ||grad R_H||²<=(2/(9 beta²)) R_H, hence q0 ||grad w||²/w <=2 q0 epsilon/(9 beta²) uniformly (O(V^-1)). This is a rank-free exact control of the extra metric-noise correction.

The actual coefficient -2 w Lambda-Lw expands to
-2tau -Z_field/3 +epsilon (Z_H-C_H+N_H),
N_H= -(Z_field/3) R_H
     +(1/162)<K_H^-1 psi_H,psi³>
     -(a/9)<K_H^-1 psi_H,|Dpsi|²>.
All explicit tau*R_H terms cancel. In particular choose epsilon=1/3 to exactly cancel the unweighted high-field curvature fluctuation Z_H/3:
**-2 w Lambda-Lw = -2tau -C_H/3 - Z_notH/3 + N_H/3.**
The geometric thermal constant supplies >.3733 of nominal adjoint damping; the bare negative-mass growth is at most .3125 for tau>=-.15625 or .35 for tau>=-.175. Thus the purely thermal-plus-bare part would have nominal positive respective margins >.0608 or >.0233 before the true nonlinear N_H and the nonzero-gradient input. At deepest tau=-.234 the conservative geometric lower leaves a nominal deficit .0947; a low field energy >.284 would pay the bare gap at that lower. A finite-R positive m estimate is not such a uniform proof. No asserted sign of N_H.

This is an actual physical Poisson-type thermal corrector calculation, not the assumption of uniform high-mode Gaussian variance. It shows which signed nonlinear remainder must be paid to turn the candidate metric into coercivity. The weight w is unbounded but at finite R polynomial with actual moment bounds; localization justifies the displayed stationary identity.

## 3. A strict deterministic obstruction to a naive uniform pointwise argument

One might try to declare N_H uniformly bounded above by a function only of Z_field and R_H, or small compared to the geometric margin. That assertion is false even within precisely the original retained high modes.

Construct real normalized Fourier wave packets psi_R. Let p0=(floor(R/2),0,0), delta=1/100000, m_R=floor(delta R), M=(2m_R+1)^3. Put Fourier coefficient (2M)^(-1/2) on the disjoint boxes p0+[-m_R,m_R]^3 and their negatives, zero elsewhere. They are conjugate symmetric, all high and retained eventually, mean zero, Z_field=Z_H=1. The sup norm is <=sqrt(2M). Every active wavevector norm differs from .5 by <=2 delta for sufficiently large R, so on these boxes ||K_H^-1-4I||_op<.001 and ||K_H^-1||<=5; R_H remains bounded between absolute positive constants.

The quartic spatial average Q=||psi_R||_4^4 is a sum of nonnegative Fourier products. Restrict to two positive and two negative boxes, with ordered pair sums equal. The additive energy of a box is >=M^4/(4m_R+1)^3>=M³/8 by Cauchy. Each fourfold product has coefficient (2M)^(-2). Hence Q>=M/32. Also ||psi_R³||_2<=||psi_R||_infty² ||psi_R||_2<=2M. Therefore
<K_H^-1 psi_R,psi_R³> >=4 Q-.001 ||psi_R³||_2 >= .123 M > .12 M.
The active term grows much more slowly: ||Dpsi_R||_2<=1, ||Dpsi_R||_infty<=sqrt(2M), so
|<K_H^-1 psi_R,|Dpsi_R|²>| <=5 sqrt(2M).
At fixed Z_field=1, R_H uniformly bounded, the cubic term makes
**N_H(psi_R) >= (.12/162) M - (5a/9) sqrt(2M)-O(1) -> +infinity.**
There is no change to the cutoff, no arbitrary external field, no actual simulation or sample in this counterexample; these are admissible deterministic configurations at increasing original R. Thus this positive quadratic corrector CANNOT give a uniform negative q-gradient energy coefficient for all field states. Adding a bounded wrapper depending on R_H alone does not automatically remove the localized cubic problem. This is a counterexample to the pointwise proof approach, not to existence or absence of original criticality. It explains why unconditional global Q moment bounds cannot be treated as pathwise controlling the gradient-weighted N_H.

## 4. Weighted regular-slice reconciliation; no double counting of thermal curvature

For an actual regular slow critical candidate, 272f6906 gives weighted moment generator balance E_f L R_H=o(1) for each bounded Lipschitz nonnegative normalized q gate f(Z) of positive asymptotic weight. The proof extends to R_H: H has kappa>=beta, so R_H has uniform moments; L R_H has uniform second moment from ||K_H^-1 psi_H|| and projected cubic / derivative moments (using the weighted P3 bound where necessary). Its trajectory increments are stationary; replace the time-zero label by the contemporaneous one using actual normalized microscopic slowness as in 272f. Thus
E_f[-2 w Lambda-Lw]=-2 E_f[w Lambda]+o(1).
In particular adding C_H to the already computed actual restoring factor without paying N_H would double count. For a q-slice label (not an arbitrary actual semigroup gradient l), a genuine positive weighted direct moment still follows:
R_H<=Z_field/(18 beta²).
If Lambda<0, then R_H |Lambda|<= Z_field (t0-Z_field/6)/(18 beta²)<=t0²/(12 beta²), t0=.234. With epsilon=1/3 and actual E_f Lambda>=.095,
liminf E_f[w Lambda]>=.095-.234²/(36*.19²)>.052.
This is a q-label weighted direct restoring statement only. It is not legitimate to use it with l² unless one independently controls the state-dependent actual semigroup q-gradient weight. The coupling from v in section 1 is conservative but has no a priori sign.

## 5. Precise improved next target

This calculation gives a new actual q-gradient thermal corrector and an explicit adversarial failure mode. A successful pure analytical first-gate exclusion needs either (i) a different local/conditional metric handling the true cubic remainder under actual derivative weights (not just R_H and Z_field), or (ii) an actual uniform integrability/mixing estimate for l² N_H and the nonzero low response, consistent with 7060542. Alternatively demonstrate a real fixed-drive critical sequence satisfying the exact required low-source singularity. A pointwise thermal noise argument or an unconditional scalar Q bound cannot substitute for that.

The actual zero-field fixed-drive critical limit, actual camera index difference and Jp singular direction remain unresolved. Gate D remains OPEN. The actual soft-labeled EPR result and conditional finite R3 A<B are unchanged.
