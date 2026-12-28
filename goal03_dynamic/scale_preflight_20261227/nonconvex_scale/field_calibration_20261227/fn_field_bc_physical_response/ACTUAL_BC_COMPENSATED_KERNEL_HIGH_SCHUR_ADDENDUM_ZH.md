# b,c 传播核的物理校准余项与真实 passive HH conditional score Schur

承接 ACTUAL_BC_PHYSICAL_HESSIAN_RELATIVE_ENERGY_ZH.md，原 actual finite-dimensional interacting passive line J=0（为原 fixed-drive 物理响应的真实 reference，非 Gaussian replacement），不把其 high conditional gap 转给 active μ。无新增物理积分/确认。这里只给 exact low score Schur 与可核查条件，low kernel uniform smallness 未证。

## 1. Pure-J contamination is a propagated kernel residual after actual calibration

Root shared kernel O_{h,V} as previous report, correct sign convention δ^-_μ. At true reversible line, independent physical pure J response after gradient mass/field/λ compensation has score s_J^cal, physical solenoidal derivative V=P_sol F_J unchanged by those gradient sources. Pure J Hessian is exactly 4〈s_J^cal,O_{h,V}〉 (provided chart second drift compensation gradient as stated). Let C be finite span of independently calibrated **actual static observables** (e.g. SH, actual field/mass outputs; not presumed canonical p). If physical compensation exactly enforces 〈s_J^cal,c〉=0 ∀c∈C, then
 **F_JJ^cal(h)|eq=4〈s_J^cal,(I−Π_C) O_{h,V}〉.**
Π_C actual μ-L² projection. Calibration existing measured direction SH forces only that component zero, not residual propagated kernel. Original Gaussian stress test λ/J cancellation of SH/F″(0) but finite h source nonzero illustrates this algebra; not evidence of actual scaling. Split O residual into Π_L and Q_H, where Π_L is true conditional expectation on low Fourier modes. Prior actual passive high conditional E^-1 coefficient can price Q_H; no existing estimate forces (Π_L−Π_C) or general Π_L(I−Π_C)O small. Π_C need not commute Π_L unless C observables low-only; do not silently interchange. This is specific physical observable-kernel closure condition; no independent p redefinition.

## 2. True high conditional Gibbs Ward converts kinetic pure-J mean into thermal/quartic

Take fixed fractional high H, k nonzero low, p,q∈H with p+q=k. Conditional passive Gibbs high coordinates are smooth strongly convex because K_H+r≥η_H>0. Exact complex Fourier integration by parts (conjugate coordinate derivative, Γ(X_p,X_q)=δ_(p,−q)):
 E[(K_q+r) X_p X_q + (u/6) X_p C_q | X_L]=δ_(p,−q)=0, C_q=(Pφ³)_q.
No uniform external H contribution in nonzero high modes. Adding p↔q gives
 E[(K_p+K_q)XpXq|L]=−2r E[XpXq|L]−(u/6)E[Xp Cq+Xq Cp|L].
Define E_k=½Σ_H XpXq, T_k=Σ_H Xp Cq (sums symmetric ordered). Physical HH source VJ=2PφΔφ has Fourier coefficient −Σ_H(Kp+Kq)XpXq; Vλ=−P|∇φ|²−2PφΔφ has coefficient ½Σ_H(Kk+Kp+Kq)XpXq. Thus exact actual conditional means:
 **E[VJ_HH,k|L]=E[4r E_k+(u/3)T_k|L]**,
 **E[Vλ_HH,k|L]=E[(Kk−2r)E_k−(u/6)T_k|L].**
Let μ_Z=E_μ||X||² (this true passive reference, not active calibration substitution), r_eff=r+u μ_Z/2, T_k°=T_k−6 μ_Z E_k. Then
 **E[VJ_HH,k|L]=E[4r_eff E_k+(u/3)T_k°|L]**,
 **E[Vλ_HH,k|L]=E[(Kk−2r_eff)E_k−(u/6)T_k°|L].**
Actual leading high kinetic weight removed exactly in conditional mean. Bare λ=J=−g gives −g E[(Kk+2r_eff) E_k+(u/6)T_k°|L], consistent true passive HH Ward. This is non-Gaussian exact conditional source identity, not a claim E_k or T° small. Even if scalar r_eff bounded, actual conditional quartic term remains.

## 3. Exact conditional low static score Schur and hidden feedback fee

In L²μ true reversible generator L0=−A, Π_L conditional expectation given all low modes, Q_H=I−Π_L. Use orthogonal block operator/form A_LL=Π_L A Π_L, A_HL=Q_H A Π_L, A_LH=A_HL*, A_HH=Q_H A Q_H. Actual stationary physical score s_F solves A s_F=r_F=δ^-_μ F. Split s_L=Π_L s_F,s_H=Q_H s_F; r_L likewise. High conditional BL gives actual form A_HH≥η_H I on Q_H (no global low gap). Weak Schur elimination legitimate by high coercive form:
 s_H=A_HH^-1(r_H−A_HL s_L),
 **(A_LL−A_LH A_HH^-1 A_HL)s_L
       = δ^-_{μ_L} E_μ[F_L|X_L] − A_LH A_HH^-1 Q_H δ^-_μ F.**
Direct r_L term equality is weak: low test w ⇒〈r_F,w〉=E F_L·∇_Lw, then conditional expectation. For physical pure J, its HH component in this first term is exactly thermal/quartic conditional source above; lower legs and compensation must still be kept. No replacement of high hidden response by average drift or passive minimizer alone.

Second term is genuine hidden response correction. For arbitrary smooth centered low test w (spatial function associated with ∇_L w denoted I_L(∇_L w)),
 |〈A_HL w,A_HH^-1 r_H〉|
 ≤η_H^-1/2 ||A_HL w||₂ ||A_HH^-1/2 r_H||₂
 ≤η_H^-1/2 ||A_HL w||₂ ||F||₂.
The latter energy dual bound follows ≤||F||₂||∇test_H||₂ from physical divergence source. Crucially
 A_HL w=Q_H [(∇_L U)·∇_L w],
 so squared norm is actual conditional low drift covariance tested against ∇_L w, not full Hessian. High conditional BL applied to ∂_w U with fixed low w gives
 ||A_HL w||₂²≤ (u²/(4η_H)) E_μ ||P_H(φ² I_L(∇_L w))||₂²,
 since high-low quadratic kinetic/mass Hessian is zero, mixed quartic Hessian=(u/2)P_H φ² P_L. Consequently genuine actual upper
 **|〈w,A_LH A_HH^-1 r_H〉| ≤ u/(2η_H) ||F||₂ ||P_H(φ² I_L(∇_L w))||₂.**
This is a specific relative high conditional feedback fee, no hidden dynamic spectral gap assumed.

As physical R grows with u=R/3 and η_H∼R², naive true quartic moment E∫φ⁴=O(R²) and bounded finite-camera w derivative yields only O(1) factor before ||F||₂, not enough to conclude independent p suppression. Moreover no uniform inverse of low Schur is paid and projected low source phase/thermal terms need signed control; physical B differential score rank prevents assuming all J contamination lies in removable high sector. These are exact remaining actual operator conditions, not a stationary claimed cancellation. Do not extend this passive conditional Gibbs IBP/gap to true active nonzero J without new physical estimates.

No new physics. Combined with actual Hessian kernel and weighted finite-gap propagation, this supplies genuine high-block cancellation and a concrete low static score obstruction, not a proof of original fixed-drive Jp upper or Gate D.
