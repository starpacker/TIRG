# First gate: cap total direct active shell return on a regular critical weighted slice

Original continuous fixed-drive zero-field M1. Pure analysis, no extra physical integration. This is an actual weighted-moment certificate and exact retarded response upper for the **sum of individual same-low-history active direct returns**. It excludes a whole isolated mechanism of cancellation in a positive-mean part of the prospective branch; it does not settle the conservative, coupled-shell or cross-history feedback. Gate D remains OPEN.

## 1. Exact positive-mean active-only sign and budget

Take a regular slow critical candidate under the explicit hypotheses of 272f6906 (including actual q normalized microscopic-time slowness). Use any bounded Lipschitz standardized-q modulation f with E f² bounded away from zero, normalize E f²=1 and denote E_w=E f²[.]. The weighted full actual limiting identities and score bounds of 272f6906 apply with weight f². The weighted mean q tends to the same m since S->0. If one uses unbounded standardized W/sqrt(S), first truncate the modulation and pass to the limit only with independently justified uniform mixed moments.

For an individually contracted thin shell H at physical radius beta∈[1/4,1], recall the stored same-low-history retarded tangent T_H along the **actual full stationary field** and its advanced adjoint. Let x=P_H psi, r=P_H(psi-m)^2, F=f x, Z=f r. The direct q-shift response of its high tangent is
```
w_H=-(1/6)T_H(2m F+Z).
```
The contribution to the q-force solely through the active vertex (the conservative cubic return is not included) is
```
B_a,H[f] = -(a/3) <f(-Delta)x, T_H(2m F+Z)>.
```
Inner products include stationary expectation. Let E_F=<F,T_H F>>=kappa_H ||T_H F||² and also >=kappa_H||T_H*F||² by actual time-energy and adjoint identity, as in f666b53. For beta-normalized relative thin width delta_H, write -Delta x=beta² x+d_H, ||d_H||<=2 beta² delta_H||x||. For m>0 this yields the strictly nonpositive linear part plus a controlled quadratic cross:
```
B_a,H <= -(2 a m beta²/3) E_F
        +(a beta²/3) ||Z|| sqrt(E_F/kappa_H)
        +width_H
      <= a beta² ||Z||²/(24 m kappa_H) +width_H .
```
The last estimate is just completion of a square in sqrt(E_F), not a passive or self-adjoint approximation. The width fee is bounded by (2a beta² delta_H/(3 kappa_H)) ||F||(2m||F||+||Z||). Choose all disjoint fixed integer-width radial shells in [1/4,1]. Using the already verified physical interior contraction margin from 0f60734, for sufficiently small relative width (e.g. <=1/1,000,000, hence eventually for fixed integer width) one may take beta²/kappa_H<=6/5 at tau>=-.234. Indeed with C_delta=3.66+327 delta+.0002, A=9(1-delta)^2, B=(.5832/.99) C_delta²/4, kappa_H/beta² >= A-B(1+beta)^2-.234/beta². This concave function of beta on [1/4,1] has minimum at an endpoint; both endpoint values exceed 5/6 by exact rational arithmetic. Same bound eventually along the actual boxes.

The disjoint-shell width fees sum to o(1) by Cauchy and total weighted field/centered-square powers, not the number of shells times a crude fee. Thus
```
sum_H B_a,H[f] <= (a/(20 m)) C_r + o(1),
C_r = E_w integral (psi-m)^4 - (E_w integral(psi-m)^2)^2.
```
In this formula C_r is an upper on the total nonzero-shell centered-square power (subtracting the square of its spatial expected mean, by Jensen). The signed return is a sum of separately prescribed-history tangent responses. Cross-shell interactions in the simultaneously responding full system are not claimed independent or paid by this sum.

## 2. Actual weighted centered-square budget and exact certificate

With the actual weighted moment notation z=E_w integral psi², Q=E_w integral psi⁴, Y=Q-z², G=E_w integral |Dpsi|², actual weighted q balance gives M3=E_w integral psi³=18a G-18tau m in the regular slow limit. Hence the **actual source** budget above is exactly
```
C_r = Y+8m² z-4m⁴-72 a m G+72 tau m² .
```
No Gaussian closure. The shared limiting weighted stationary moment/score relations from 272f6906 are exactly the input to the existing 76dc6c actual exact score/radial bounds. In particular at tau>=-.234: G>=.353, G<=.526, Q<=8.125², Lambda=tau+z/6>=.095, and m<1.775. Also the weighted score projection J,g uses the actual directional moment bound. The proof in f666b53 supplies the strict mean upper; m is a positive candidate here, not a proven sign for all original stationary laws.

The included Fraction-only covering calculation checks each (z,m,tau) rectangle (z steps 1/5 up to sqrt(Qcap), m steps 1/20 up to the strict envelope, negative mass slabs 1/40 through -.234) against the exact weighted constraints:
- actual directional score lower recursion with Lambda upper rounded upward by 1/100, Y upward to 1/8, original exact geometric spectral sums;
- z>=m²+J and Q upper; improved radial Y bound from 76dc6c using actual G/g and the centered-score residual;
- mean interval feasibility using |M|<=sqrt((z-m²-J)(Y-4m²J)) and 18aG in its real lower/upper range;
- maximize 4u(2 z-18t-u) over u=m² in each rectangle, subtract the strict lower 72a mG, and use safe Lambda lower max(.095,z_lower/6-t_upper);
- a strict outward a upper, no measured m or Q substitution.

The code returns an exact rational upper of (a/20m) C_r/Lambda over every remaining rectangle; run.py verifies the following conservative strict caps (see RESULT.json for exact fractions and box counts):
```
m >= .65 : < .97
m >= .70 : < .87
m >= .80 : < .76
m >= 1.0 : < .70.
```
All are in the original window tau>=-.234 and regular weighted slow candidate stated above. The signed total direct active-shell return can therefore not alone pay order-one actual restoring cancellation when a candidate mean is at least .65. At m>=1 its upper is below 70% of the actual restoring coefficient. This is stricter than merely proving a sign of one linear UV term. R4 and R5 empirical means exceed one, but they cannot prove the critical mean is positive or at least .65.

## 3. Exactly what remains
The linearized direct **active** return is not the whole B0. The conservative force return, shell coupling, the predicted center dependence on other histories and remaining bulk observation innovations are not bounded by this active-only inequality. No claim that B0<Lambda overall, no actual criticality finding, and no Gate D pass. Do not substitute weighted local moment feasibility for actual conditional feedback. This result narrows the unresolved physical mechanism without acquiring any data.
