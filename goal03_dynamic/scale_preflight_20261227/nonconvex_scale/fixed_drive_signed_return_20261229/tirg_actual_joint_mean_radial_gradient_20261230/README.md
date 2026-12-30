# Joint mean/radial actual-force certificate, and exact gradient energy bounds

Original zero-field continuous full M1, a=.18 sqrt(3), no new trajectories. First gate remains INCONCLUSIVE. This tightens the required hidden-force lower bound, not its missing uniform upper. R6 replacement cancelled by owner; no confirmation data.

## 1. Use the same actual residual in the mean and radial equations

Notation from d4b2971: z=E integral psi^2, m=Eq, signed score projection U over nonzero real modes; J=E||U||², g=E||DU||², w=psi-m-U, d=E||w||²=z-m²-J, r=psi²-z-2mU, B=E||r||²=Y-4m²J, W=E||Dw||²=G-g, G=E||Dpsi||². Here norms/inner products include the actual invariant expectation. Let M=<r,w>, A=18n-18 tau z-z². The two exact balances are
```
18a G = m(z+2J+18 tau)+M,
A = (162-18am)g+162 W+Y+9a<r,Delta w>.
```
Indeed the score projection makes the cross terms between w and U, r and U vanish modewise. The cutoff implies E||Delta w||²<=W, and <w,Delta w>=-W.

A first strict improvement over the independent radial/mean relaxations uses κ>81a²/4 with κ≥18am and κ≤162:
```
9a |<r,Delta w>| <= κ W + c B,     c=81a²/(4κ)
(1-c)Y <= A -(162-κ)G -(κ-18am)g -4c m²J.
```
The genuine full-field G lower (.353 or .3429, prior 018c2e0) can now be used in the same radial certificate. Select the best of fixed κ in {8,12,16,24,32,48,64,96,128,162} subject to sign bounds; no stochastic optimization.

A second way directly combines the two balances before Cauchy:
```
M = k(A-162G+18am g-Y) + <r,w-9ak Delta w>,
||w-9ak Delta w||² <= d+(18ak+81a²k²)W.
```
Young with coefficient k>0 on B cancels the Y term exactly:
```
M <= k[A-(162-18am)g-4m²J]+d/(4k)
     +[4.5a-(162-81a²/4)k]W.
```
This bound shares the residual rather than paying two independent worst cases. The certificate B checks all k=1/100,...,80/100 with nonpositive W coefficient; algebraically combine g and G coefficients with actual score floors and full G lower. For positive m, the mean's first term is at most m(18D-2m²-2d) if Lambda<=D; for negative m, at most |m|(18t-|m|²-3J-d). The exact interval subdivision follows the pinned original d4b2971 code. All floor iterations use rational arithmetic, outward square roots and prior score geometry. No trajectory sampling.

| tau >= | improved Lambda lower | improved Lambda²/K lower (rounded down) |
|---|---:|---:|
| -.234 | .095 | .028801 |
| -.20 | .127 | .049824 |
| -.175 | .145 | .064136 |
| -.15625 | .160 | .076772 |
| -.30 | .021 | .001548 |

Run python run.py and python floor.py from this directory. Lambda floors are proved by interval exclusion (not fitted); the conditional-force floors also use the weighted radial bound above and the existing actual K <= (Lambda+sqrt(Lambda²+Y/36))/2. If a regular critical candidate has u=I_m/V->0, actual D_force=V E Var(b_q|q) must still exceed those floors in liminf. The deepest R4 held-out cubic empirical risk .02793 is now below its theoretical eventual threshold .028801, but R5 risk .03553 is above it. Neither point estimate establishes a uniform upper, actual criticality or no-go. Do not claim any Gate D pass.

## 2. A new full-field gradient stationarity certificate

Define G2=E integral (Delta psi)², Agrad=E integral psi² |Dpsi|² and C=E integral (-Delta psi)|Dpsi|²; n2=V^-1 sum_k kappa_k². Since Delta psi lies in the cutoff subspace, exact stationary gradient energy balance is
```
9 G2 + tau G + Agrad/6 = n2 + a C.
```
No projection residual in this identity. A direct Fourier inequality controls the cubic activity term with the *same* nonnegative gradient energy Agrad. For a unit direction e let f=D_e psi. Periodic IBP gives integral f^4=-3 integral psi f² D_e f. Cutoff implies the directional bandwidth of f² is <=2, hence integral f²(D_e f)²=(1/4) integral |D_e(f²)|² <= integral f^4. Cauchy gives integral f^4<=9 integral psi² f². Average over unit directions in three dimensions to obtain integral |Dpsi|^4<=15 integral psi² |Dpsi|² exactly, since directional fourth and second averages are |Dpsi|⁴/5 and |Dpsi|²/3.

Improve the trace-only Cauchy by using the traceless Hessian H0=Hess psi-(Delta psi)I/3. IBP shows integral Hess psi(Dpsi,Dpsi)=-(1/2) integral Delta psi |Dpsi|². Thus H0 pairs with the traceless dyadic of Dpsi to give -(5/6) integral Delta psi |Dpsi|². Parseval gives ||H0||²=(2/3)||Delta psi||² and the squared traceless dyadic is (2/3)|Dpsi|⁴. Hence
```
|C| <= (4/5) sqrt(15 Agrad G2) = sqrt((48/5) Agrad G2).
```
Using the exact positive quartic gradient energy in the stationary equation and completing squares separately gives
```
(9-(72/5)a²) G2 <= n2 + t G,
(1/6-(4/15)a²) Agrad <= n2 + t G.
```
Both coefficients strictly positive at physical a²=.0972. In sufficiently large boxes n2<2.514 (sphere moment 4pi/5), and prior actual G upper .526/.553 yields G2<.346971 and Agrad<18.736387 at tau>=-.234, or G2<.352604 and Agrad<19.040594 at tau>=-.30. Thus actual fourth gradient moment also uniformly bounded by 15 Agrad. This is an actual whole-field, all-volume derivative certificate; not a proof of concentration of the hidden-force spatial average. It separates available ultraviolet control from the still-unpaid long-wavelength connected correlations.

No new physical integrations, no altered model or camera, no Gaussian reference. Distinguish the stronger necessary force thresholds from actual D upper required to decide gate 1.
