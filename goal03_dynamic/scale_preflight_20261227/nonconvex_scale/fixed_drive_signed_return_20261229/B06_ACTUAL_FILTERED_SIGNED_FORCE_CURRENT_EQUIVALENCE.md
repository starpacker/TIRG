# Actual current-power equivalence using only ordinary filtered hidden-source correlations
2026-12-30. Original fixed-drive continuous zero-field M1, −.222≤τ≤0. This strengthens f41641d (sufficient primitive supremum condition) to a necessary AND sufficient quadratic spectral condition. No new physical samples or confirmation access. The new criterion is still unpaid on actual negative-mass data.

## 1. Radial good event plus actual restoring window
Let q, W=q−m, A, H_m, fixed physical interval L>0 and actual shift h∈[0,L] retain their original meaning. Set e_h=Δ_h q, F_h=Δ_h H_m−W(s)Δ_h A/6, paired with the secant k_h of 9ffaa259, so de_h=−k_h e_h ds+F_h ds+√(2/V)dB_h^Δ. We know k_h≥J0(s+h)≥−.234 and over a sufficiently long fixed T the homogeneous multiplier≤ρ=e^{-dT}<1 except P≤V^-8.

We now use a separate actual radial path bound. Worker round5/r4/conditional/CONDITIONAL_ZH.md §§3,7 gives fixed-polynomial-window radial tail for Z=∫ψ², Q=∫ψ⁴ (the shallow-bound iteration extends to −1≤τ≤0; only the coarse constant envelope is needed). In particular there is a fixed Z_* and P(sup_{[0,T+L]} Z>Z_*)=O_p(V^-p) for any fixed p. On this event |k_h|≤K_* by q²,A≤Z, uniformly in h. On its complement polynomial moments and arbitrary tail exponent pay O(V^-1/2) in each L² estimate below. The root J0 proof uses only the independent restoring window through −.222; it is NOT extended by the radial bound.

## 2. Upper: remove the primitive supremum rigorously
Z_h(t)=∫_0^t F_h(s)ds. On the good radial event, the force response is exactly
$$
 Z_h(T)-\int_0^T Z_h(s)k_h(s)e^{-\int_s^T k_h}\,ds,
$$
whose norm is at most ||Z_h(T)||₂+K_*e^{.234T}√T (∫_0^T E|Z_h(s)|² ds)^(1/2). On the bad radial event the unintegrated representation has kernel at most e^{.234T}; polynomial force moments and arbitrary tail bound pay O(V^-1/2). For the noise term the earlier pathwise terminal kernel variation estimate costs O(V^-1/2) uniformly in h, independently of the radial bound. The homogeneous factor is ≤ρ except the restoring bad event, whose homogeneous L² fee is O(V^-2). By stationarity and absorption,
$$
 \|e_h\|_2\le C_T\left[\|Z_h(T)\|_2+
 (\int_0^T E|Z_h(s)|^2 ds)^{1/2}+V^{-1/2}\right].
$$
The stationary spectral measure ν_{F_h} includes its mean squared as a possible atom at zero. For t≤T the second moment of its primitive is exactly ∫|∫_0^t e^{iωs}ds|² dν_{F_h}; the kernel is ≤C_T/(1+ω²) (bound by min(t²,4/ω²)). Thus defining U_X(s)=∫_0^∞e^{-u}X(s-u)du and P(X)=E U_X² for not necessarily centered X,
$$
 E e_h^2\le C_T[P(F_h)+V^{-1}].
$$
No supremum of F or primitive or full stationary density is needed.

## 3. Lower: the same condition is necessary
Filter the exact shifted equation with the unit exponential kernel. Integrating the semimartingale derivative by parts gives in L²
$$
 U_{F_h}=e_h-U_{e_h}+U_{k_h e_h}-N_h
$$
where N_h is the difference of two original unit-filtered zero-mode Brownian noise contributions, ||N_h||₂≤2/√V (original noise intensity 2/V, overlapping filtered intervals need not be independent). At a single stationary time the radial good event gives ||k_he_h||₂≤K_*||e_h||₂+O(V^-1/2) after paying the rare tail as above. The unit-filter map is an L² contraction by Minkowski. Therefore
$$
 P(F_h)\le C[E e_h^2+V^{-1}].
$$
Combining both directions, uniformly in h∈[0,L],
$$
 \boxed{1+V E|\Delta_h q|^2\asymp 1+V P(F_h).}
$$
Integrate in h and use actual current/variogram equivalence (974a00d):
$$
 \boxed{1+V P(j)\asymp_{T,L} 1+\frac{V}{L}\int_0^L P(F_h)\,dh.}
$$
This is a true equivalence for original stationary current growth, not just a sufficient inequality. It does not require independent hidden histories, conditional Gibbs laws, a small hidden-field score, or full high-band contraction.

## 4. Exact signed quadratic form and why slow source amplification is different
By linearity U_{F_h}=Δ_h U_{H_m}−U_{WΔ_h A}/6. In particular the unweighted source term averaged over h has exact band-pass power
$$
 D_L(U_{H_m})=2\int\frac{1-\operatorname{sinc}(L\omega)}{1+\omega^2}\,d\nu_{H_m}(\omega)
 \asymp_L\int \frac{\omega^2}{(1+\omega^2)^2}\,d\nu_{H_m}(\omega).
$$
The comparison follows from the positive continuous ratio away from zero, sinc Taylor at zero and bounded sinc at infinity; atom zero cancels. Slow amplified H_m power can therefore be large while this band-pass power is O(1/V). The signed cross with U_{WΔ_h A} must be kept; dropping it is only a sufficient triangle bound, not necessary.

## 5. Exact polynomial normal-form equivalent
Use f=cA/2+c²C/6 and actual reaction residual R with H_m+L_gen f=R+constant from 4db8978. The original f martingale has unit-filtered variance (1/V) E||∇f||²=O(1/V). The stationary semimartingale identity is U_{L_gen f}=f−U_f−N_f. Hence
$$
 U_{F_h}=\Delta_h(U_R-f+U_f)-U_{W\Delta_h A}/6+\Delta_h N_f .
$$
The noise difference L² cost≤C/√V uniformly in h. It follows, in both directions after adding 1, that
$$
 \boxed{
 1+VP(j)\asymp
 1+\frac{V}{L}\int_0^L E\left|\Delta_h(U_R-f+U_f)-\tfrac16 U_{W\Delta_h A}\right|^2dh
 }.
$$
This retains all actual signed cancellations, removes both order-a and order-a² explicit gradient-energy channels, and requires only ordinary quadratic correlations of scalar path functionals (finite-T force supremum no longer needed). The reaction residual contains the real order-a³ projected term and must not be replaced by unprojected dynamics.

Together with the earlier original source-growth result, the fixed-mass-window susceptibility χ satisfies 1+χ ≍ 1+V[C_H]_+ plus the boxed quadratic form times V/L as written. Here C_H=Cov(q,H_m) is the independent static debt. One exact relation is C_H=Cov(q,R)+E[f j]: since f has zero q derivative, the symmetric Dirichlet cross E∇f·∇q/V=0 and E[q Lf]=−E[f Lq]=−E[f j]. This last equation does not bound the mixed instantaneous current term solely using P(j).

## 6. Scope and actual next debt
If existing authorized negative-mass histories include A,H_m (or the complete R and f), this is a direct signed quadratic measurement/proof target, no full-density reconstruction or primitive supremum. No such certified actual weighted power or C_H scaling is presently available. Do not infer their value from the comparator or change the protocol. Gate D remains OPEN. Original positive/negative critical exponent test and nonzero independent ξ remain separate.

Pinned inputs: f62f4ce57f7e7b624e75487ac78e21776fffe44d, 9ffaa25932080d99991997f534584747da83dd76, f41641d2636f704060467617060c1ec23455f9d3, 4db8978a53213c874ef06daedc6ba775ffb843be, 974a00d5657749ea82280967ef84a613ca8df5ed; worker a27605f168881a6725614e34f54bdbd9035225f5 round5/r4/conditional/CONDITIONAL_ZH.md.
