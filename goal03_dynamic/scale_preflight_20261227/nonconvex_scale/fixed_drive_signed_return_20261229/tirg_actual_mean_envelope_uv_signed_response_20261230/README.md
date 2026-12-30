# First gate: actual uniform magnetization envelope and signed same-low-history UV return

Original physical fixed-drive h=0 M1, no new integrations, no independent calibration, no confirmation data. First gate still INCONCLUSIVE. This improves actual stationary mean bounds and gives a signed direct tangent result; it does not infer the total statistical feedback from a same-low-history response.

## 1. Actual full-law mean envelope

Use score projection, exact shared mean/radial balances and same actual G lower/upper from 76dc6cc and 018c2e0. Let m=Eq, z=EZ, E G=G, Y=E integral(psi²-z)², J=E||U||²,g=E||DU||²,r=psi²-z-2mU,w=psi-m-U,d=z-m²-J,B=Y-4m²J,M=<r,w>, W=G-g. The exact equations are
```
18a G=m(z+2J+18tau)+M,
A=(162-18am)g+162W+Y+9a<r,Delta w>,
A=18n-18tau z-z².
```
The prior shared residual inequalities can also be used with **opposite sign**:
```
-M=k(A-162G+18am g-Y)+<r,-w-9ak Delta w>,
||-w-9ak Delta w||²<=d+(-18ak+81a²k²)W,
-M <= k[A-(162-18am)g-4m²J]+d/(4k)
        +[-4.5a-(162-81a²/4)k]W.
```
For M instead of -M, the coefficient is [+4.5a-(162-81a²/4)k] as proved previously. Both use the *same* stationary score residual and the original cutoff. Also |M|<=sqrt(d B).

For m>=M0>0, a lower bound on the right-hand mean equation must not exceed the actual upper 18a G; for m<=-M0, an upper bound must be at least the actual lower 18a G. The included standard-library interval checks divide the mass into intervals -t_hi<=tau<=-t_lo of width <=.025, keep z<=sqrt(EQ), enforce z>=m²+J, and bound Lambda<=z_upper/6-t_lo. On each rectangle solve the conservative score floors using the signed.py geometric sums with outward rounding for Lambda and Y. The common radial inequality is
```
(1-c_k)Y <= A-(162-k)G-(k-18am)g-4c_k m²J,
c_k=81a²/(4k),
```
for k>=18am, k<=162 and c_k<1. Retain both the actual G_min and the actual EQ upper Y<=Q_upper-z_lower². Use the appropriate joint residual sign together with |M| bound, split all non-excluded rectangles. All input rational and root bounds outward, no polynomial fit or stochastic draw. Run python run.py, exact result in RESULT.json.

| mass window | rigorous eventual true mean interval |
|---|---:|
| tau>=-.234 | -0.800 < m < 1.775 |
| tau>=-.20 | -0.700 < m < 1.640 |
| tau>=-.175 | -0.500 < m < 1.550 |
| tau>=-.15625 | -0.400 < m < 1.480 |

The negative allowance is real: **the proof does not establish m>0**. Positive empirical R4/R5 mean does not exclude a different thermodynamic branch. The upper endpoints are strict actual full stationary bounds, not those empirical mean measurements; this matters for the active sign threshold below.

## 2. Actual same-low-history tangent with arbitrary stationary modulation

The original D-B10 explicit shell contraction source has now been recovered and checked against its previous exact archived rational certificate: [fn_field_B10_explicit_shell_scope/REPORT_ZH.md](https://github.com/starpacker/TIRG/blob/445ac1564afe92062300ac9a8ce0987b453b705d/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_B10_explicit_shell_scope/REPORT_ZH.md) gives width fraction <=1/25000, tau>=-1 and kappa>=.05, retaining quartic dissipation. [Interior extension 0f60734](https://github.com/starpacker/TIRG/commit/0f60734ed1f2220d520367bc8ae4dec94d9858a0) gives individual fixed-width shells at radius beta>=.25 and tau>=-.234, uniform eventual rate kappa_H>=.11. No assertion of simultaneous contraction of their union.

Fix such a shell H with central physical radius beta and relative width delta_H. Let x=P_H psi, r_H=P_H(psi-m)^2, u_H=P_H psi²=2m x+r_H, K=-Delta, A_H(t)=P_H Db(psi_t)P_H along the *true full stationary path*. Define retarded response operator T_H on stationary shell signals by solving z'=A_H z+g from remote past. Its integral representation is well-defined by pathwise contraction. The stationary Hilbert inner product includes spatial pairing and expectation. By the energy identity and stationary time boundary cancellation,
```
<f,T_H f> >= kappa_H ||T_H f||²,  ||T_H||<=1/kappa_H.
```
The advanced adjoint T_H* is obtained from the same true tangent kernel by Fubini, solves the backwards adjoint equation and satisfies the identical quadratic inequality. No reversibility, static Hessian inverse, or independent history is assumed.

Let f(t) be any square-integrable stationary scalar modulation with appropriate finite mixed moments, e.g. normalized actual zero-mode fluctuation W/sqrt(S). Perturb the prescribed low q history mathematically by eps*f(t) holding its other low coordinates and high noise fixed; initial derivative is zero in the remote past. This is a direct directional derivative of the high solution, not new physical sampling, nor a derivative of the posterior conditioning measure. Since the active drift is independent of uniform q, this gives w_f=-(1/6)T_H(f u_H). The q-force return direction from H is v_H=-u_H/6+2aKx. Define the signed direct same-history return
```
B_H[f]=<f v_H, w_f>.
```
The sign refers only to this causal forced high response, not to the full E[W b_q]/S including other low-history changes/current and center terms.

Set alpha=m/3, gamma=2a beta²-m/3, F=f x, Z=f r_H, E_F=<F,T_H F> >=0. Then when 0<m<6a beta² (so alpha,gamma positive),
```
B_H[f] =
 -alpha*gamma E_F
 + (alpha/6)<Z,T_H F> - (gamma/6)<F,T_H Z>
 + (1/36)<Z,T_H Z> + remainder_width.
```
The leading mean-linear active/conservative combined return is **nonpositive**, for arbitrary stationary scalar modulation, no commutation with the retarded kernel and no assumption f varies slowly. Near the shell, ||(K-beta²)x||<=2 beta² delta_H ||x||. Therefore |remainder_width|<= (2a beta² delta_H/(3 kappa_H)) ||F|| (2|m| ||F||+||Z||) (a conservative bound). For the other terms, both retarded and advanced energy identities imply ||T_H F||,||T_H* F|| <= sqrt(E_F/kappa_H). Hence
```
B_H[f] <= -alpha*gamma E_F
 +(alpha+gamma)||Z|| sqrt(E_F/kappa_H)/6
 +||Z||²/(36 kappa_H) +|remainder_width|.
```
In particular for alpha*gamma bounded away from zero, completing the square removes F entirely:
```
B_H[f] <= ||Z||²/(36 kappa_H) *
 [1+(alpha+gamma)^2/(4 alpha gamma)] +|remainder_width|.
```
Thus the *linearized direct positive return* on these UV shells must be paid by the genuine quadratic centered source P_H(psi-m)^2 or by the small width fee, not the positive-mean linear term. This uses the signed active contribution rather than simply taking absolute norms.

At the actual a=.18 sqrt(3), 6a=1.870614... . Therefore the proved stationary mean upper bounds imply this sign condition for **every positive-mean candidate** in the respective windows for beta>=.98,.94,.92,.90 (all fixed-radius shells in contraction scope). It is not unconditional on the unknown sign of m. For nonpositive m or other radii the displayed algebra remains valid but the leading term need not be nonpositive. No use of a claimed fitted magnetization curve.

For disjoint individual shells in any band with alpha gamma uniformly positive and kappa_H bounded below, summing the width fees is O(max delta_H) times the total variances of f psi and f(psi-m)^2 by Cauchy, not the number of shells times an unweighted error. Cross-shell *response transfers* and changing other low histories are NOT included. Controlling the actual quadratic centered source energy and predictable cross-history regression remains necessary for an original critical no-go. In particular the source may mix into critical operators; a static unconditional local Q bound is not a small spectral covariance bound.

No trajectory added, no physical q perturbation performed. The uniform m envelope and signed same-history inequality are actual analytical advances, not a first-gate PASS.
