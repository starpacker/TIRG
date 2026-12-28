# Recovered actual original b,c power fixed-gap upper

2026-12-28. Same original R3, r=u=1,H=0,g=.02, h=.004 and b,c common camera pair. Inherits exact original density and old moment certificates from recovered TIRG_Phase03_mixing / phase_shared archives (parent verified SHA). No new physical runs or graph rebuild. This is an actual conditional absolute upper on signed moment, not sign or critical power.

For raw centered f=S_b−P_b,g=S_c−P_c, define α=2q_b=41.948,β=2q_c=95.948, F=μ[fP_tg−gP_tf], q comparison rates used as algebra shifts only. R_i=(L+α_i)f_i=2 Re(Xbar_i D_i)−mean; D actual drift minus reference OU. From old verified Hodge $v=U+T$ (T residual), reverse D^- =D0−2T, D0=D−2U. Thus R_i^- is centered 2Re(Xbar_i D0_i)−4Re(Xbar_i T_i). Exact ODE
 (∂+α)(∂+β)F=S(t)=〈R_b^-,P_tR_c〉−〈R_c^-,P_tR_b〉,
 F(0)=0,F′(0)=2M_bc.
True stationary Lp contraction and centered constants drop inside source:
 |S(t)|≤R0b₂ Rc₂+R0c₂ Rb₂+4t_b X4_b Rc₄+4t_c X4_c Rb₄.
Old X4,D4,D04,T2 data from base/density_history_filter/moments.json, base/density_odd_center/center.json, partner/finite_gap_high_leg_g4.py conditions. R₂≤2X4D4, R0₂≤2X4D04. For R4 construct exact single-mode degree≤4 Wick polynomial from original pentad_controls12.py D(k) and normalized stationary P_i bounds. No new stationary graph. Use true density L² transfer with σ=.4251917227372341 and full Gaussian Hermite hypercontractive bound:
 ||R_i||_{4,μ}≤(1+σ²)^(1/8) [Σ_d 7^d ||R_{i,d}||²_{2,γ}]^1/2.
Positive square roots exact outward; rank0 mean covered by entire old P_i interval. Compare with simple D8×X8 upper; choose smaller valid. Numerical:
 b R2≤.345740183,R02≤.384038957,R4≤3.403203879,X4≤.281854900,t≤.010468577.
 c R2≤.172012728,R02≤.157467562,R4≤1.789877186,X4≤.182425730,t≤.006146374.
Thus exact uniform S_fee≤.156890899470 (old moment-only fallback .280...). Then F(h)=2M_bc K(h)+∫₀ʰK(h−s)S(s)ds. With parent verified actual static |M_bc|≤.0001680971 (13 stationarity controls), directed exp Taylor:
 **|Fraw(.004)|≤.000002070176887265, |Fraw(h)|/h≤.000517544221817.**
Exact Fraction ledger BC_RECOVERED_TRANSPORT_FEE.json SHA 36a587d6159afddb030a0cb02696a36d4f9afa0a60667e1cdd027f1578084468, source bc_recovered_transport_fee.py. All assumptions original density certificates and static M upper maintained. This improves rough .0000028922 using pure D8×X8, but target signed second difference curvature ~2.09e−9; no sign and cannot infer subpower scaling. Previous high-leg signed transport estimates only for actual linear D_c & quadratic D_e X_b + D_b X_e, not new power residuals, so not transferable. New signed S′ ≈.0443, or M2≈13.36, or direct weighted source difference fee below2.09e−9 still required. No full Gate or measured current change.

Later same-physics, parent independently certified tighter static |M_bc|≤.000137808908 after g4 dual. Keep old actual source S bound unchanged. Exact update BC_UPDATED_STATIC_TRANSPORT_FEE.json SHA 15321ac09ccd943aebf22d762be155878adfdc5e8e04a726bc99e95405457683 gives |Fraw(.004)|≤1.885916349903e−6. With inherited original P_bP_c≥.047734*.020851=.000995301634,
 **normalized |F(.004)|≤.001894818902611** (old .002079949250103).
For comparison with known normalized resonance lower~1.84e−5, this upper is ~103× larger (old113×). Not comparable as KL shares, no signed finite-gap claim, no Jp scaling. No changes to readout or physical protocol.
