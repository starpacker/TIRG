# First gate: true low-band hidden-feedback trace and localization of the transformed active vertex

Original full zero-field fixed-drive M1. Pure analysis; no trajectory acquisition or confirmation access. Gate 1 remains INCONCLUSIVE.

## 1. Upgrade a scalar q criterion to the entire soft band, without assuming zero marginal current
Let L_R be any finite set of real orthonormal retained Fourier directions (including zero if desired), r_R=dim L_R. It may grow as R increases. X=P_L psi, b_L=P_L b, and rho_X is the actual marginal stationary density. In coordinate convention dpsi=b dt+sqrt(2/V)dW, define
```
s=partial_X log rho_full,  s_X=partial_X log rho_X=E[s|X],
K_L=E|s|²/V, U_L=E|s_X|²/V,
D_L=V E|b_L-E[b_L|X]|²,
Lambda_L=sum_{j in L}(9 kappa_j²+Lambda).
```
Here K_L,U_L,Lambda_L are traces, not per-coordinate averages. The actual conditional mean drift generally carries a **nonzero divergence-free marginal current** j_X(X)=E[b_L|X]-s_X/V. The identity div_X(rho_X j_X)=0 implies E[j_X dot s_X]=0 after testing against log rho_X (cutoff and tail limits). It does not imply j_X=0. Therefore, using full density integration by parts in each retained coordinate and conditional expectation,
```
E[b_L dot s]=Lambda_L,
E[E(b_L|X) dot s_X]=U_L,
Lambda_L-U_L=E[(b_L-E[b_L|X]) dot (s-s_X)].
(Lambda_L-U_L)^2 <= D_L (K_L-U_L).
```
This is exact even in a multi-dimensional active marginal with circulating currents. The active term has vanishing expected directional diagonal (translation symmetry); the cubic mean contributes EZ/6 to each diagonal, as in previous actual directional Fisher bound.

Consequently let a prospective physical critical band have max kappa_j=o(1) and U_L/r_R=o(1) (e.g. per-coordinate normalized *joint* marginal Fisher bounded after standardizing by its actual covariance, and smallest connected power of that band tends to infinity). The original directional all-mode bound (018c2e0) reads
```
I_j/V <= (Lambda+9*kappa_j²
 + sqrt((Lambda+9*kappa_j²)^2+Y/36+(4a²/3)*kappa_j²*EG))/2
```
using the same actual Lambda and Y as the q formula. Because EG and Y are uniformly bounded and Lambda has a strictly positive uniform lower, K_L/r_R is bounded by the q upper envelope plus o(1). Thus the strict actual scalar threshold from 76dc6cc is inherited per direction:
```
liminf D_L/r_R >= c(t)
```
with c(.234)=.028801594..., c(.20)=.049824817..., c(.175)=.064136036..., c(.15625)=.076772849..., c(.30)=.001548908.... Unlike the q-only threshold, this D_L conditions simultaneously on ALL chosen critical low coordinates. The force fluctuation that must survive is genuinely from the complement, not simply unexplained collective motion within the soft band. No replacement of actual full law by clamped high law. No claim that U_L necessarily vanishes from variance divergence alone. A truly independent conditional complement-force upper below this threshold would exclude that candidate; current local moment bounds do not imply it.

## 2. Exact all-mode quadratic transform and sharp cutoff boundary term
P is the original Fourier-ball projection; c=a/9; define Phi=psi+c P(psi²)/2, an observable, not a globally invertible coordinate change. For the finite stochastic dynamics,
```
L P(psi²)/2 = P(psi b)+n*1,  n=N/V,
P(psi Delta psi) = Delta P(psi²)/2-P(|Dpsi|²).
```
Thus, exactly at every retained frequency,
```
L Phi = 9 Delta Phi - tau Phi - P(psi³)/18
        -c*tau P(psi²)/2 -c P(psi P(psi³))/18
        +c*a P(psi P(|Dpsi|²)) + c*n*1.
```
The explicit active gradient vertex a P|Dpsi|² cancels completely, not just its spatial average. The multiplicative Itô noise of Phi must of course be retained in dynamical use.

Writing the cubic in the pointwise composite phi_loc=psi+c psi²/2 gives
```
L Phi = 9 Delta Phi - tau Phi - P(phi_loc³)/18 + P(Hloc)+R_bd,
Hloc = c*n - c*tau psi²/2 + c psi⁴/36
       +c*a psi |Dpsi|² + c² psi⁵/24+c³ psi⁶/144,
R_bd = c P[psi (1-P)(psi³)]/18
       - c*a P[psi (1-P)(|Dpsi|²)].
```
At k=0 both boundary terms vanish identically. At a nonzero retained k their Fourier sums have **only** p in the interior cutoff boundary strip |p|<=1, |k-p|>1, hence |p|>1-|k|. For fixed lattice low index that strip shrinks physically as R increases. It is not correct to discard these terms solely from its mode count: the actual stationary spectral mass of the strip, including projected-product cross correlations, must be controlled. This isolates the obstacle for extending the exact positive zero-mode source theorem to a genuine low-frequency family, and shows why naive unprojected Cole-Hopf cancellation would change the problem.

For the active boundary contribution by Parseval/Cauchy, at a retained Fourier coefficient k,
```
E |R_bd,act(k)| <= c*a sqrt(E ||P_strip(k) psi||² E || |Dpsi|² ||² ).
```
Use the actual previous gradient theorem, E|| |Dpsi|² ||²<=15 Agrad, not a Gaussian estimate. This bounds the coefficient in terms of genuine strip power; does not prove the latter vanishes. The cubic boundary term needs the actual outside cubic product norm (not merely its projected norm); no hidden assumption of full sixth-moment bounds is made.

## 3. Actual projected nonlinear-force energy is uniformly finite
Set Q=E integral psi⁴, z=E integral psi², P3=E ||P(psi³)||², Agrad as in 76dc6cc. Stationarity of integral psi⁴ gives
```
27 Agrad + tau Q + P3/18 = 3 n z + a E<P(psi³),P(|Dpsi|²)>.
```
Projection is self-adjoint and Delta psi belongs to its range. The previous exact directional Bernstein bound yields E||P|Dpsi|²||²<=15 Agrad, so the right-hand activity correlation is at most a sqrt(15 Agrad P3). Completing the square in sqrt(Agrad) gives
```
(2-5a²)/36 * P3 <= 3 n z + t Q.
```
At physical a²=.0972 the coefficient is .0420555555...>0. Using previous actual sqrt(Q)<8.125 / 9.230, z<=sqrt(Q), n<4.189 for sufficiently large R, P3<2795.221 for tau>=-.234, and P3<3365.817 for tau>=-.30. This is an actual uniform projected cubic-force bound, not an upper bound on full E integral psi^6 and not a small conditional variance. Together with gradient moments it controls total projected force energy, but no inference of spatial mixing or of a disappearing cutoff strip follows.

**Next exact proof debt:** control the genuine conditional complement force D_L per growing soft mode (or its signed covariance) and the actual outside-product strip. This would be substantially stronger than another unconditional single-box curvature estimate. Do not replace actual h=0 by an independently calibrated protocol or claim Gate D PASS.
