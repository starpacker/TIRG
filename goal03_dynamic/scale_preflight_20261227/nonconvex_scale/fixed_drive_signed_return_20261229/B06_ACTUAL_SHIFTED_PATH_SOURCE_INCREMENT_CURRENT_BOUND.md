# Actual shifted-path source increment bound for current power
2026-12-30 original continuous zero-field M1, fixed drive, −.222≤τ≤0. Builds on the actual J0 window extended in f62f4ce. No new data.

## Exact same-path shift equation
Use q,η,A,G,C,m,W,H_m from the actual source ledger. For fixed h≥0 let e_h(t)=q(t+h)−q(t), Δ_h f(t)=f(t+h)−f(t). Subtracting the two actual additive-noise integral equations yields
$$
 de_h=-k_h e_h\,dt+F_h\,dt+\sqrt{2/V}\,dB_h^\Delta(t),\quad
 F_h=\Delta_h H_m-W(t)\Delta_h A/6,
$$
where
$$
 k_h=\tau+A(t+h)/6+[q(t+h)^2+q(t+h)q(t)+q(t)^2]/18
 \ge J_0(t+h)\ge-.234.
$$
Here B_h^Δ(t)=B_0(t+h)−B_0(h)−B_0(t)+B_0(0). It need not be Brownian or adapted to a common filtration; never use Itô isometry with it. The equation is a continuous path integral relation.

## Fixed-time pathwise estimate
Take fixed T for actual J0 satisfying P(bar J0≤d)≤V^-8, d=.00005 on this mass range. Stationarity permits the same bound on any shifted window. Integrating factors are finite-variation functions; integration by parts with the continuous B_h^Δ gives noise absolute value bounded by √(2/V) C_T sup_{0≤t≤T}|B_h^Δ(t)|, C_T=2+2(.234)T e^{.234T}, as in the reconstruction proof. The L² norm of this supremum is at most 4√T by triangle inequality and Doob on each original increment interval separately, uniform in h, even for overlapping windows.

The solution multiplier M_h≤ρ=e^{-dT} on the good event and ≤exp(.234T) otherwise. Since e_h(0) has uniform fourth moment, the excess part of M_he_h(0) has L² norm O(V^-2). The forcing convolution norm is ≤e^{.234T}T ||F_h(0)||₂ by stationarity and Minkowski. Hence
$$
 \|e_h(T)\|_2\le\rho\|e_h(0)\|_2+C_T'(\|F_h(0)\|_2+V^{-1/2}).
$$
Actual joint stationarity makes the e_h norms equal. Absorb ρ and apply triangle:
$$
 \|q(h)-q(0)\|_2
 \le C[\|H_m(h)-H_m(0)\|_2+\|W(0)(A(h)-A(0))\|_2+V^{-1/2}].
$$
Constants depend only on the inherited fixed restoring window, not on h or R.

## Direct current-power criterion
For fixed physical L>0 let D_L(f)=L^-1∫_0^L E|f(h)−f(0)|² dh. Set
$$
 B_L=L^{-1}\int_0^L E[W(0)^2(A(h)-A(0))^2]\,dh .
$$
Minkowski over h gives
$$
 D_L(q)\le C[D_L(H_m)+B_L+V^{-1}].
$$
Using the actual variogram/current-power comparison, this implies
$$
 P(j)\le C_L[D_L(H_m)+B_L+V^{-1}].
$$
Thus actual finite-lag increment variation of the hidden source and one weighted hidden-variance increment suffice for uniformly bounded VP(j). Unlike P(H_m) itself, D_L(H_m) can be O(1/V) even if H_m has amplified, extremely slow fluctuations. It does not require conditional density scores, critical-scale H marginal concentration, or an assumed reversed q drift. It leaves separate static feedback C_H debt intact.

For reference a generator-based route gives D_L(H_m)≤(2L/V) E||∇H_m||²+(2L²/3) E[(L_gen H_m)^2] by Itô and Jensen, with first term O(1/V) from actual gradient bound. The bottleneck is the actual centered drift and weighted A increment B_L; no estimate of either at 1/V is claimed. A fourth-moment estimate for B_L needs actual standardized zero-mode shape and genuinely small A increments, not unweighted stationary means or synthetic data.

No fresh acquisition or camera protocol changes. Gate D remains OPEN. Sufficient variogram certificate, not evidence it passes. Inputs: f62f4ce57f7e7b624e75487ac78e21776fffe44d, 974a00d5657749ea82280967ef84a613ca8df5ed.
