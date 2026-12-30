# First gate: common quadratic metric for actual full high-block contraction and signed full active response bounds

2026-12-30. Original 3D continuous zero-field fixed drive a=.18 sqrt(3). No new integration or confirmation access. Two new results: (1) a **pointwise** common quadratic contraction of the full simultaneous high union, replacing the earlier time-integrated small-gain-only result, (2) a strict **full active direct same-complement return** bound in three shallower mass windows. Neither identifies actual endogenous conditional low-history feedback with a prescribed-complement tangent or proves original criticality.

## 1. A single common metric, not a shell sum

Let H be ANY retained real Fourier subspace invariant under K=-Delta, with beta²<=K_H<=1. In particular H is the full union of radii >=beta. C=9K_H+tau. The actual same-complement Jacobian is A=−C−P_H M_{psi²}P_H/6 + A_a, A_a v=2a P_H(Dpsi dot Dv). All psi backgrounds are in the original full ball; no bound on their amplitudes is required.

Choose s=6/25=.24, G=I−sK_H, M=G^-1 (strictly positive, 0.76 I<=G<=I). The following is exact for any real v in H. Put P=||psi v||², Q=||v Dpsi||². Spatial integration by parts and the radius-2 product support give
    <Kv,psi² v>=||D(psi v)||²-Q,  ||D(psi v)||²<=4P.
Consequently the actual adjoint energy obeys
    <Gv,A* v>
     =-<Gv,Cv>-P/6+s||D(psi v)||²/6-sQ/6
       +2a<v Dpsi,DGv>
     <=-<Gv,Cv>-(1-4s)P/6+(6a²/s)||DGv||².
Only one square completion of the last active term against -sQ/6 is used. In spectral variables k=physical radius squared the resulting restoring coefficient relative to G is
    F_s(k)=9k+tau-(6a²/s)k(1-sk).
F_s is strictly increasing because 9-6a²/s>0. Thus at tau>=-.234, for all backgrounds,
    <Gv,A* v> <= -kappa_s ||G^1/2 v||² - (1-4s)||psi v||²/6,
    kappa_s=9 beta²-.234-(6a²/s)beta²(1-s beta²).
Exact rational checks metric.py/METRIC.json:
- beta=.19: kappa_s=.003937032072 >0;
- beta=.20: .02973312;
- beta=.25: .178903125;
- beta=.55: 1.806791445;
- beta=.60: 2.20678272.

This is a genuine common metric with 4% quartic damping retained. No time-average-only qualification. By congruence with M, the actual forward form is
    <M w,A w> <= -kappa_s ||M^1/2 w||² - (1-4s)||psi M w||²/6.
Indeed substitute v=Mw in the adjoint inequality, and use G M=I. Notice the retained quartic is psi M w, not psi w. The Euclidean evolving tangent satisfies
    ||U(t,r)|| <= (1-s)^(-1/2) exp(-kappa_s(t-r)),
uniform in actual paths and R. It covers the entire 99.3141% high union at beta=.19. This strengthens 5b3f41f (integrated stability) and does not require a deterministic Euclidean shell multiplier.

The identical inequality holds for exact nonlinear finite secants with the same prescribed complement: average over the straight segment of full fields psi_u in the Jacobian. Averages commute with the fixed metric, constants are unchanged. It follows that the prescribed-complement high equation has a unique global solution: compare with zero high state, bound continuous external forcing P_H b(L) on compact intervals, apply the contraction to the difference and prevent finite-time escape. Exponentially forgetting the initial high state permits a causal pullback predictor along the actual continuous low history, whenever the forcing is subexponential in the remote past (at fixed R this follows from actual stationary all-order moments and compact-time increment estimates).

For the actual high process compared to its deterministic same-complement predictor a, error d=x-a follows the exact adapted secant SDE with noise sqrt(q) dW_H, q=2/V. For even p>=2, M-energy Ito and Holder give
    d/dt (E||M^1/2 d||^p)^(2/p)
    <= -2kappa_s (E||M^1/2 d||^p)^(2/p)
       +q[Tr M+(p-2)||M||].
Consequently its stationary/pullback Lp deviation is O_p(sqrt(q rank(H))). This is an actual *unconditional* error bound with endogenous low paths, no anticipative stochastic convolution. For the whole high union rank~V, this estimate is O(1), not vanishing. True conditional directionwise B02 concentration for that union does not follow automatically; its noisy path-action curvature estimates still use small shell rank and convolution geometry. The fixed-metric pointwise estimate, however, removes the missing stability premise.

## 2. Full active signed direct return, including all active input/output iterations

Use the weighted regular slow candidate of 272f6906, normalize E f²=1. Work on a finite time interval, time/expectation/spatial inner products normalized consistently, with zero-initial retarded and zero-terminal adjoint. B=fP_H psi²/6, D_a=2afP_H Kpsi. Write T for the **actual full active** high retarded inverse, not T_C. B_dir=<B-D_a,T B>. Define chi=T*(B-D_a), v=f-chi. Set X=C^1/2 chi, x=||X||, P0=||psi v||², Q0=||v Dpsi||², d0=E||chi(0)||²/(2T), d_K analogous derivative endpoint. In particular d_K<=d0. Let
    M0=Lambda-B_dir, e=M0-tau=<f psi²,v>/6.
Since A_a* f=D_a, the exact adjoint response equation is
    -partial_t chi + C chi=P_H psi² v/6-A_a* v.
No time derivative of f is needed. Test chi and Kchi:
    e=P0/6+x²+d0+2a<v Dpsi,Dchi>,
    Q0=||D(psi v)||²+6d_K+6<KX,X>+12a<v Dpsi,DKchi>.
Subtract the first identity from the second with its correct coefficients:
    Q0=||D(psi v)||²-P0+6e+6(d_K-d0)
       -6||(I-K)^1/2 X||²-12a<v Dpsi,D(I-K)chi>.
Use radius-2 product Bernstein, k in [beta²,1], d=9+tau/beta²>0 and delta²=(1-beta²)/d. Then
    ||D(I-K)chi|| <= delta ||(I-K)^1/2 X||.
One square completion gives the crucial full-actuated derivative bound
    (1-6a² delta²) Q0 <= 3P0+6e.
That is different from assuming a sign of any individual active return. All active input recurrences are present in chi. Use the energy e itself, with p²=P0/6 and k2=24a²/[d-6a²(1-beta²)]:
    e >= p²+x²-sqrt(k2) x sqrt(3p²+e).
For any rational theta between 3k2/4 and 1, Young yields
    (1+k2/(4theta)) e >= (1-theta)x² + (1-3k2/(4theta))p².
Thus e>0 (zero would force p=x=0 while z=E f² integral psi²>0). Actual weighted Cauchy and B source control also give
    p²>=6e²/z, x²>= (z-6e)² (9 beta²+tau)/Y
when z-6e>=0. Here Y=Q_weight-z² is the original actual weighted variance (not Q0); the high projection is nonzero, so ||B||²<=Y/36.

These inequalities can rule out M0<=epsilon without any unknown actual tangent norm: if tau>=-t and M0<=epsilon then 0<e<=t+epsilon. For each rational z,Y,tau rectangle, use zlo,zhi,Yhi, th=-tau_lower, kap=9beta²-th and upper k2. Let
    AA=(1-theta)kap/Yhi, BB=(1-3k2/(4theta))*6/zhi.
As long as zlo>6(th+epsilon), the necessary inequality is
    1+k2/(4theta) >= AA*(zlo-6e)^2/e+BB*e.
Minimize right exactly over 0<e<=th+epsilon: it is AA*zlo²/e+(36AA+BB)e-12AA*zlo, decreasing to its unique interior minimum or the upper endpoint. Outward rational roots and fixed theta choices yield a strict contradiction in the accepted boxes. No source direction, operator pairing, or additional experiment is selected from data.

## 3. Exact current signed proof scope

full_signed.py uses the same actual weighted moment floor geometry as 8d22a88, covering each of the four original mass windows with lambda lower .095/.127/.145/.160. It includes the active tangent and active readout jointly (unlike the base comparison). For M0<=0 the following strict rational exclusion margins were verified:
| tau lower | high cutoff beta | min necessary-inequality gap |
|---|---:|---:|
| -.15625 | .55 | >.12831 |
| -.175 | .65 | >.12869 |
| -.20 | .80 | >.11790 |
The most negative window -.234 remains inconclusive even beta=1 in this conservative certificate; all failed cutoffs retained. full_margin.py repeats the same proof for M0<=.002. At the three listed cutoffs its exact contradiction gaps are >.08485, >.08761, >.07572 respectively. So **the entire actual signed active+conservative directly responding high union cannot fully cancel restoring in these three windows, leaving a strict eventual margin >.002** under the regular weighted candidate and prescribed-complement definition. Finite-time averages, weighted limits and terminal fees are explicit; no clamped replacement of the actual background. No conclusion about other low histories is made. The proof requires actual regular weighted slice moments, not assumed Gaussian closure.

## 4. What is still not proved

Joint high-band pointwise metric stability and full signed direct return bounds now exist. Critical low-frequency response and the cross-history correction linking prescribed-complement response to true stationary conditional feedback are indispensable. The deepest mass window remains unexcluded. Neither proof resolves true criticality, the actual critical family information ordering/exponents, nor Gate D. Original fixed-box conditional IA<IB remains independently verified. No new integration, no confirmation access, solo analysis.
