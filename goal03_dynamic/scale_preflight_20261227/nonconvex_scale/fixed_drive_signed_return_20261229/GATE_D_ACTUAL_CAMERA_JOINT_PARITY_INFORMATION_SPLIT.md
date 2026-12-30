# Gate D: exact joint camera baseline and physical drive-parity information split

Original two noisy five-frame cameras, fixed physical drive signs +/-a, actual continuous stationary law, any retained R where the frozen modes exist. No new trajectories. Algebra is exact for actual probability densities; there is no perturbative claim about their critical scaling. Original fixed finite-box conditional IA<IB remains complete; Gate D is open.

## 1. Shared camera baseline: an exact information difference, not independent error budgets
Let C contain the two common frozen modes a=(1,0,0), b=(1,1,0), with identical measured frames/noise. A adds c_A=(1,2,0) and B adds c_B=(2,1,0). This is the exact archived selection (879275e ACTUAL_CAMERA_HODGE_ROWS.md). For either camera j and forward/reverse movie densities P_j,Q_j, their common marginal P_C,Q_C is the same original law. Thus chain rule gives
```
I_j = I_C + E_{P_C} D(P_j(extra|C)||Q_j(extra|C)).
I_B-I_A = increment_B - increment_A.
```
The common baseline cancels exactly, no estimate of its small KL needed for this difference. For the joint sign-independent quadratic certificate let M_j=(P_j+Q_j)/2, h_j=(P_j-Q_j)/(P_j+Q_j), and h_C=E_{M_j}(h_j|C). Under reversal, M_j invariant and h_j odd. Exact I_j=E_{M_j} f(h_j), f(h)=2h arctanh h. This uses the symmetry to remove the term odd under reversal. Since f''(h)=4/(1-h²)^2>=4 on (-1,1),
```
I_j-I_C = E_{M_j}[f(h_j)-f(h_C)-f'(h_C)(h_j-h_C)]
         >= 2 E_{M_j} Var(h_j|C).
```
If |h_j|<=rho<1 globally then increment_j <= 2 E Var/(1-rho²)^2. Otherwise retain the actual tail price for this Bregman residual; cannot apply central bound outside its domain. All measures/conditional expectations here are true noisy original movies, no passive reference.

## 2. Exact parity split of B: sign-odd residual after removing sign-visibility baseline

The real field involution U psi(x)=-psi(x+pi*e_1) exchanges physical drive signs while preserving zero external field and all other parameters. It commutes with time reversal; symmetric noise and the unchanged camera observation map transfer it to the output. A's three selected k_x are odd, so U is identity on A. B has two odd k_x and one even k_x, so induced B involution S flips exactly the third-mode readings in each frame. Coordinates can equivalently be real sine/cosine pairs. Exact P_-^A=P_+^A and reverse analog; on B, P_-=S P_+, Q_-=S Q_+. This is not a small-drive assumption.

For B write P=P_+^B, Q=Q_+^B as densities under a common dominating measure. Let N=(P+Q+SP+SQ)/4 and define the dimensionless signed components with respect to N:
```
r=(P+Q-SP-SQ)/(4N)  (S-odd, reversal-even)
t=(P-Q+SP-SQ)/(4N)  (S-even, reversal-odd)
u=(P-Q-SP+SQ)/(4N)  (S-odd, reversal-odd)
P/N=1+r+t+u,  Q/N=1+r-t-u.
```
N is invariant under both involutions; actual B midpoint is (1+r)N, sign-averaged B midpoint N. Its actual signed h_+=(t+u)/(1+r). Averaging with S gives the exact quadratic identity
```
E_{M_+} h_+²
 = E_N [(t+u)²/(1+r)]
 = E_N t² + E_N[(u-r t)²/(1-r²)].
```
Vanishing support points handled by continuity and the corresponding zero probability; positive Gaussian readout gives positive densities. Thus
```
I_B >= 2 E_N t² + 2 E_N[(u-r t)²/(1-r²)].
```
More strongly, form a labelled joint law of equiprobable physical drive signs and B movie, forward/reverse. Discarding the sign label gives B sign mixture I_mix. The labelled joint KL equals I_B (since its two components are related by a bijection). The conditional mean signed direction at fixed output, under the labelled midpoint law, is t. The exact conditional variance of this sign-labelled signed direction is (u-r t)²/(1-r²), because sign conditional weights are (1+/-r)/2. Therefore strong convexity gives
```
I_B-I_mix >= 2 E_N[(u-r t)²/(1-r²)].
```
For A the whole sign-labelling gain is exactly zero. This identifies the genuine odd observable contribution in B and protects against a misleading statement that a sign-odd witness alone automatically lower-bounds the gain. The product r*t is the exact sign-visibility baseline that must be paid. For a test T,
```
E_N[(u-r t)²/(1-r²)] >=
  (E_N[T*(u-r t)])² / E_N[(1-r²)*T²]
```
when denominator positive. If T is S-odd and time-odd, E_N T*u equals one half of the actual plus-sign time-odd contrast (directly by involutions); the r*t correction must still be estimated. Bound it jointly, not as an independent rare event. A deterministic sufficient bound on the correction is |E_N T*r*t|<=||rT||₂||t||₂. This is an exact finite-drive, fixed-h route from a signed witness to extra B information without using a missing Taylor expansion as theorem. No numerical correction bound is asserted here.

## 3. Use for the actual same-family objective
First obtain a true critical family and physical length/clock. Seek joint bounds on common conditional increments and odd residual (u-r t), using actual time-centered observation densities on all scales. Reuse the exact parity decomposition when pricing common even terms. This does not imply B>A solely from symmetry: the even conditional A increment, B even increment and tail prices still need actual comparison. Nor does it guarantee 2 theta_B-theta_A or Jp dominance. The original fixed-R conditional certificate 94ecc4c proves only that local order. This algebra supplies a common-baseline-free comparison and an explicit *joint* residual target for future scaling, without presupposing weak drive is uniform in criticality.

No new physical integrations, no altered acceptance, no claim of finite-g asymptotic sign or Gate D completion.
