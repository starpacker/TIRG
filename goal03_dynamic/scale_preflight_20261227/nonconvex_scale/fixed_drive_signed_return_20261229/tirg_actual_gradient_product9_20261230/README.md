# Sharper Fourier gradient-product inequality, actual moment caps and signed high return

2026-12-30, original fixed-drive zero-field continuous M1. Independent analytic result; exact rational scans use no physical integration or samples. Gate D OPEN. This improves the moment and pathwise inputs of the first gate, not an original zero-field critical/no-critical proof.

## 1. Deterministic gradient-product inequality (full sharp Fourier ball)

Let u=D psi, W=<|u|^4>, G=<|u|²>, A=<psi² |u|²>, spatial average normalized. The spatial Fourier cutoff is 1 in physical units. Both u tensor u and |u|² have Fourier support <=2. Set C=<u tensor u>. Integration by parts on the physical torus gives the exact tensor identity
 W = -<psi u, div(u tensor u + (|u|²/2) I)>.
Indeed u is a gradient, div(u tensor u)=(D²psi)u+u Delta psi and (1/2) D|u|²=(D²psi)u.

By Parseval, using the zero-mode removal from differentiation and the sharp bandwidth 2,
 ||div(u tensor u)||₂ <= 2 sqrt(W-||C||_F²) <= 2 sqrt(W-G²/3),
 ||D |u|²||₂/2 <= sqrt(W-G²).
Minkowski, Cauchy, and (2 sqrt(x)+sqrt(y))²<=3(2x+y) therefore give
 **W² <= A (9W - 5G²).**
If W=0 both sides vanish. Otherwise W<=9A and substitution back gives
 **W <= 9 A -(5/9)G²**, and also A>=20 G²/81 by minimizing W²/(9W-5G²) over W>=G² (the minimum is at W=10G²/9).
This strictly improves the archived factor 15, with extra signed subtraction. It is deterministic for any real retained field, no isotropic statistical law, Gaussian condition or unprojected dynamics. No assumption on actual gradient direction or state weight.

## 2. Improved true generator inequalities and moment envelopes

Original notation Z=<psi²>, Q=<psi⁴>, G2=<|K psi|²>, P3=||P psi³||², n=N/V, n2=Tr(K)/V, a²=.0972, t=-tau>=0. Exact Q row is
 LQ/4=t Q-27 A-P3/18+a<P psi³,P |Dpsi|²>+3 n Z.
Since A>=(W+5G²/9)/9 and ||P|Dpsi|²||²<=W, completing the square in sqrt(W) proves
 **LQ/4 <= tQ-(1/18-a²/12)P3-(5/3)G²+3nZ.**
Here 1/18-a²/12=.04745555..., replacing .042. Use P3>=Q²/Z for pathwise estimates.

The exact gradient row is LG/2=n2+tG-9G2-A/6+a Cgrad, Cgrad=<Kpsi |Dpsi|²>. As before write the Hessian traceless part S, Cgrad=(6/5)<S,u tensor u>, ||S||²=(2/3)G2 and ||(u tensor u)_tf||²=(2/3)W. Thus |Cgrad|<=(4/5)sqrt(W G2). Combining the stronger deterministic inequality and completing the two possible squares separately gives
 **LG/2 <= n2+tG-(9-(216/25)a²)G2-(5/486)G²**,
 **LG/2 <= n2+tG-(1/6-(4/25)a²)A-[(16/25)a²/36](5/9)G²**.
Both hold pointwise. For actual stationary means in deepest tau>=-.234, input n2<2.514,n<4.189, .353<EG<.526, E Q<8.125² from 76dc6cc and same weighted regular-slice transfer 272f. Jensen and monotonicity over this G interval give strict upper limits
 E G2 < .322816 (old .346971),
 E A <17.44913 (old 18.736387),
 E P3 <2472.774 (old 2795.221).
Use safe rational upper endpoints (e.g. .322816) in the following scan. In the original actual force pointwise scalar marginal estimate from 53ed8af, unweighted stationary ||b||_(prob,spatial L2) <=sqrt(81 EG2+t² E Z)+sqrt(E P3)/18+a sqrt(9EA−(5/9)(EG)²)<11.829, so sup p_psi(point)<1.413 (using actual n>4.188). This is an actual stricter density cap, not uniform local coercivity.

## 3. Exact rational signed full high-response extension

Independently reran the existing strict rational code resolve_tail.py and signed.py from verified 53ed8af, changing ONLY G2cap=.346971 to .322816. All other moment caps, actual regular slow slice assumptions, actual skew/mean checks, source credit, thresholds ell=.095 and direct margin epsilon=.002, and finite rational rectangle rules remain unchanged. This gives at beta=.675 a strict positive final gap .000467652973..., whereas beta=.66 and .65 remain inconclusive (preserved negative gaps). Thus in the hardest mass window the full active same-complement direct signed restoring proof with its finite-secant extension can expand from beta>=.69 to **beta>=.675 and margin >.002**. Fraction of retained ball jointly responding expands from 1−.69³=.671491 to 1−.675³=.692453125. Not all low histories, not actual criticality. Full code plus three result JSON files archived. No selection of a measured spectrum; these are deterministic spectral cells.

## 4. Strengthened pathwise actual global moment bounds on any polynomial window

Independently reuse the archived true Ornstein-Brownian score trace argument a27605f CONDITIONAL_ZH sections 3–4, on the original whole actual path. It provides the initial coarse arbitrary-inverse-power tail and spectral score trace concentration when the physical moment upper bounds hold. No collaborator work newly requested. In addition to the archived radial row
 LZ/2 <= n+tZ−8G−(1/18−a²/16) Z²,
use new Q and G rows above with P3>=Q²/Z and G2>=G²/Z. The martingale bracket of G is 4q0 G2, <=4q0 Z (since K<=1); its quadratic martingale can be handled exactly as Z on stopped polynomial windows. Each upper barrier has strict negative drift above its threshold with the preceding other bounds, and strict increasing margin; stationary coarse-bound startup and polynomial window BDG + fixed tightening margin apply as in the archived argument. The path score trace bound optimizes the same deterministic ramp; its B_h cap can now use the actual path G cap instead of the old G<=Z:
 L_h=h+Z*/6, B_h=h²+t²+h Z*/3+.0144 h G*+Q*/36.
The positive cross in (h+tau)² is conservatively discarded, and nonzero real Fourier shells include the same cosine/sine/direction averaging. This uses the actual score, not Gaussian moment replacement. Apply the radial small-ball recurrence and geometric guard of the independently read archived theorem after each simultaneous upper-bound iteration.

Exact Fraction check path9.py verifies the following STRICT rows at t=.234:
| previous strict G floor | Z cap | Q cap | G cap | new A_nonzero floor | new G floor |
|---:|---:|---:|---:|---:|---:|
|0|12|228|2.11|.635|.315|
|.315|8.70|166|1.78|.700|.339|
|.339|8.34|158|1.73|.710|.343|
|.343|8.28|157|1.73|.712|.344|

The fourth row has strict Z,Q,G drift margins .00978772,.675301,.06156519 and exact geometric score floor >.7128389/.3443257. For sufficiently large R, outside O_M(V^-M) for each fixed M on every fixed polynomial physical-time window, one therefore has A_nonzero>.712, G>.344 under original mass tau>=-.234. This extends/improves the older .707/.34 bound at tau>=-.21. It gives true positive instantaneous q-only self-tangent Lambda(psi)=tau+Z/6>.000666... uniformly on these actual high-probability windows if tau>=-.118. For the deeper search window this floor is NOT positive without extra q². In particular one must not treat this as contraction of the actual coupled q+nonzero system; backward coupling from nonzero modes remains.

## Verdict and next target

New sharper deterministic gradient-product bound, actual weighted/stationary and path moment bounds, and strictly improved signed high restoring threshold under unchanged hypotheses. These help the actual thermal corrector and low-sector action, but do not resolve the hidden endogenous low feedback, actual first criticality/no-go, physical clock or distinct camera information exponents. No new physical acquisition or confirmation. Gate D remains OPEN.
