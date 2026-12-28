# Recovered actual b,c signed first-order OU-reference preflight: static correction improves, dynamic second residual still too large

2026-12-28. Same original actual R3, original physical h=.004, no new physical trajectories, no large Poisson graph. Recovered exact original D source, g4 signed density and old actual derivative bounds. This is a mathematical comparison semigroup only, not replacement of true dynamics.

Let f=:S_b:, g=:S_c: centered under original comparison Gaussian γ (nonzero modes), actual signed F(t)=μ[fP_tg−gP_tf] unchanged by this centering. True L=L_G+D·∇, L_G comparison OU q_b,q_c, α=2q_b,β=2q_c. F_i^d:=D·∇ f_i exact degree≤4 polynomial R_i (no constant stationary recenter necessary in this expansion). Duhamel twice gives
 P_h g=e^−βh g+∫₀ʰ e^−β(h−s)P_G^s R_c ds
       +∫₀ʰ e^−β(h−s)∫₀ˢ P_(s−u) D·∇P_G^u R_c du ds,
 and analogue f. Hence static leading polynomial
 A_h=(e^−βh−e^−αh)fg + f∫ e^−β(h−s)P_G^s R_c ds −g∫ e^−α(h−s)P_G^s R_b ds.
Wick word rate λ_w=Σq_i. Kernel coefficients integrated exact via alternating exp Taylor 30 terms, each x=h max(rates)<1.4, rounded to rational grid10^-15 with paid error; signed source combines before cubic orbit projection. Full Gaussian comparison not assigned true law. In original 848 orbit g4 density correction, Eγ[g4 A_h] evaluated exact decimal×1e12 recovery and norm check as old cert, actual residual density radius ε=.345526233362120686:
 μ A_h ∈ Eγ[g4 A_h]±ε||A_h−γA_h||₂ (after actual cube projection), plus coefficient rounding fee. 1126 source orbits; g4 mean3.9686224e−9, radius1.6327708e−5, paid rounding <1.2e−16, so leading alone not sufficient.

Use independently already paid F′(0)=2M_bc to cancel leading static term. Exact F′ source=(α−β)fg+f R_c−g R_b, K(h)=(e^-αh−e^-βh)/(β−α). Reprice A_h−K(h)F′ as ONE signed polynomial (reuse same 1126-orbit scale, no controls selected by sign): mean−4.6421485e−9, radius1.5865738e−7. With actual parent g4 dual |M_bc|≤.000137808908, |K F′|≤8.3837106e−7. Corrected entire static upper ≤1.001670577e−6. Genuine static signed improvement; cannot claim complete dynamics.

True second residual fee (no signed cancellation assumed):
 |R_h|≤h²/2 ||D||_{4,μ}[||f||₂ ||∇R_c||₄+||g||₂||∇R_b||₄],
by P_(s−u) actual L² contraction and Cauchy, conditional true D4≤34.458 from restored partner/TRANSPORT_NORM_ZH.md, full Hermite rank ∇R Gaussian rates e^-λu lower each weighted rank norm, transfer to true μ via ||ρ||₂ and hypercontractivity. Exact norms fb2≤.149101831,fc2≤.065186597,∇Rb4≤12.748255159,∇Rc4≤7.946332532. Thus true unsigned remainder fee .000555691235, far larger than existing finite gap upper1.88591635e−6. This is a sufficient absolute fee, not a lower bound on actual residual. To improve best original upper with this leading certificate requires signed full residual <8.84246e−7, ~628× below crude fee. Even perfect computation of individual norm upper is not enough unless substantial actual cancellation. Do not launch high degree6 convolution/degree8 signed dynamic graph without new analytic reduction. No signed finite-gap sign or scale bound.

Files: bc_ou_first_signed_preflight.py; BC_OU_FIRST_SIGNED_PREFLIGHT.json SHA 47f32dfd85ca4a6ff43660d46c52489b22b3d68adc94404ad769c241541fefe1; BC_OU_FIRST_SIGNED_CORRECTED.json SHA 817cfb745ada2f5109946bb6cf3e9a99156b72b2db55865e11318372ae056809. Actual original best |Fraw(.004)|≤1.885916349903e−6 (normalized≤.001894818902611) from BC_RECOVERED_ACTUAL_FINITE_GAP_UPPER_ZH remains frozen. No Gate D PASS, no physical integrations.
