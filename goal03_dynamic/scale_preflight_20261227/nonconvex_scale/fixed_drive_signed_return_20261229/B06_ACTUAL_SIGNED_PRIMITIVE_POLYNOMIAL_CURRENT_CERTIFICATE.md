# Actual signed primitive current bound and polynomial residual endpoint ledger
2026-12-30 original M1 continuous fixed drive zero field, −.222≤τ≤0. Strengthens the shifted-path L² forcing estimate in 9ffaa259: fast signed cancellation in the forcing can be kept. No new trajectory or confirmation access.

## 1. Fixed-window signed forcing
Let Δ_h f(s)=f(s+h)−f(s), e_h=Δ_h q, W=q−m. As in 9ffaa259, pathwise subtraction at two actual times gives
$$
 de_h=-k_h e_h\,ds+F_h\,ds+\sqrt{2/V}\,dB_h^\Delta,\quad
 F_h=\Delta_h H_m-W(s)\Delta_h A/6,\quad
 k_h\ge J_0(s+h)\ge-.234 .
$$
Equivalently one may use the unshifted A in k_h and replace W(s) with W(s+h) in F_h; bound k_h≥J0(s) then. The coefficient and forcing must use consistent orientations.

Let Z_h(t)=∫_0^t F_h(s)ds. For the fixed T in the actual J0 certificate, the integrating factor force response is exactly
$$
 \int_0^T e^{-\int_s^T k_h}F_h(s)\,ds
 =Z_h(T)-\int_0^T Z_h(s)k_h(s)e^{-\int_s^T k_h}\,ds.
$$
The terminal kernel's total variation is at most 1+2bTe^{bT}, b=.234. Thus force response ≤C_T sup_{t≤T}|Z_h(t)|. Shifted Brownian contribution has the same variation bound and L² norm O(V^-1/2), using pathwise integration by parts, not an adapted shifted Brownian assumption. The homogeneous multiplier ≤ρ<1 except probability V^-8, and the bad-event L² fee is O(V^-2) by actual uniform q fourth moment. Stationarity identifies e_h(T) and e_h(0) norms. Absorb ρ:
$$
 \|\Delta_h q\|_2\le C_T[\|\sup_{0\le t\le T}|Z_h(t)|\|_2+V^{-1/2}].
$$
Together with the actual current/variogram identity this yields
$$
 P(j)\le C_{T,L}\left[V^{-1}+\frac1L\int_0^L E\sup_{0\le t\le T}|Z_h(t)|^2\,dh\right].
$$
The signed primitive can be much smaller than the earlier Jensen fee T² E F_h². This is a sufficient bound, not evidence of its actual magnitude.

## 2. Attach the exact original polynomial source transformation
Use f=c A/2+c² C/6 and exact H_m+L_gen f=R+c n_H/V from 4db8978. The original actual martingale identity at the two shifted intervals gives
$$
 Z_h(t)= \int_0^t [\Delta_h R(s)-W(s)\Delta_h A(s)/6]\,ds
 -[\Delta_h f(t)-\Delta_h f(0)]+\Delta_h M_f(t)-\Delta_h M_f(0).
$$
Here M_f is the martingale of actual f, with bracket (2/V)∫||∇f||² ds. On each original forward interval, Doob and stationarity give L² sup bound C_T/√V, uniformly in h; a triangle inequality handles shifted intervals even when overlapping. No independent-martingale assertion. Consequently define the actual signed reaction-plus-endpoint primitive
$$
 Z_h^*(t)=\int_0^t[\Delta_h R(s)-W(s)\Delta_h A(s)/6]\,ds
 -\Delta_h f(t)+\Delta_h f(0).
$$
The final exact sufficient current certificate becomes
$$
 \boxed{P(j)\le C_{T,L}\left[V^{-1}+\frac1L\int_0^L E\sup_{0\le t\le T}|Z_h^*(t)|^2\,dh\right].}
$$
Both leading explicit gradient-energy terms aG and a² G1 are removed from the force primitive; the endpoint of the same exact polynomial observable and its signed relation with reaction moments cannot be dropped. The third-order explicit active residual is retained, including its genuine original projection. Thus this reduction bypasses full-density score estimation and does not assume all-direction high contraction.

## 3. Next concrete proof target
Pay the single actual integrated square above at O(1/V), or establish a physical counterexample to that asymptotic bound. Because it is a sufficient condition only, failure of a loose upper bound does not prove current growth. A direct empirical check would require previously authorized scalar histories with all reaction moments/projection terms, not new samples or a camera-only movie. The static C_H branch is separate. No Gate D promotion.

Inputs: f62f4ce57f7e7b624e75487ac78e21776fffe44d (actual J0 certificate), 974a00d5657749ea82280967ef84a613ca8df5ed (actual current/variogram), 9ffaa25932080d99991997f534584747da83dd76 (shifted path), 4db8978a53213c874ef06daedc6ba775ffb843be (exact polynomial normal form), 751b0975dd64ff8fdfc1fc13d419d87120ea56ca (projection defect).
