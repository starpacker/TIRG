# Actual high-pair quartic gain subtraction: adaptive zero-mode coefficient restores global coercivity

Original M1 actual same-sign stationary full low-history filter π, analytic conditioning only. Fixed sign σ, u=R/3, g²=.0012/R, r≥−R², K*=9R², nonzero real low charge e=e_i. All high projectors fixed, H=φ_H, L=φ_L, z=X0, l=L−z. P_H+P_L=P_R. No new trajectories, no passive conditional Gibbs.

## 1. Fixed gain low power subtraction and exact quartic cancellation

h=∫e H², l_i=∫e L², α=∇_L l_i=2P_L(e L). α known from actual low history. L_H h−α·b_L includes kinetic high terms −κ0 h−2R_K, κ0=2r+2K*, plus a pure low kinetic term known under π. Trace diffusion of h,l_i zero for complete Fourier pairs and nonzero e. Exact quartic difference
  −u/3 [〈e H,P_H φ³〉−〈e L,P_L φ³〉]
  =−u/3 ∫e (H−L)(H+L)³ + B4,
where B4=+(u/3)[〈(I−P_H)eH,φ³〉−〈(I−P_L)eL,φ³〉]. This is exact ambient projection, including outer cutoff; e fixed shift so boundary ranks O(R²). Bulk (H−L)(H+L)³=H⁴+2LH³−2L³H−L⁴, removing all L² H². Pure-low L⁴ term is known and has zero conditional covariance. Active difference similarly 2σg∫e(H−L)β+Bβ with Bβ=−2σg[〈(I−P_H)eH,β〉−〈(I−P_L)eL,β〉].

Write βHH,i=d h+R_K, d=K*−K_i/2, β_i=βHH,i+βrest,i. Exact low mode drift b_i=−(K_i+r)X_i−u C_i/6+σg(d h+R_K+βrest,i), C_i=∫e φ³. Active zero component −2σg z β_i combines with kinetic residual. Thus before substitution, scalar −(κ0+2σg z d)h and kinetic −2(1+σg z)R_K. Fixed θ absorption leaves scalar damping κθ+θu z/(σg)+2σg z d, where κθ=κ0−2θd. For θ=1/16 and Z/R≤50, |z|≤√(50R), κθ≥14.875R², worst subtract .0625*(√50/(.06√3))R²+18*.02√150 R²≈8.6614R² (K_i term only improves bound at fixed q if d≤K* and d≥0). Thus ≥6.21R², confirming root cutoff arithmetic. Outside cutoff this is not uniform.

## 2. Adaptive gain removes the need for rare radial coercivity split

Choose θ_eff=θ+σg z, known under π (not changing physical dynamics; no smallness/interval restriction on θ_eff needed for exact algebra). In −2(1+σg z)R_K substitute fraction coefficient −2 θ_eff R_K using b_i identity; retains exactly −2(1−θ)R_K. Scalar contributions −κ0 h−2σg z d h+2 θ_eff d h=−κθ h. Gain coefficient becomes
  ζ=α−2 θ_eff/(σg) e_i^coord
   =2P_L(e l)−2θ/(σg)e_i^coord,
because α zero part is 2z e_i^coord. Actual conditional gain a=Covπ(h,b_L); exact augmented relation L_H h=ζ·b_L−κθ h+R+known.

For active bulk, +2θ_eff βrest cancels original −2σg z βrest; zero HH part already absorbed. Therefore remaining active bulk is
  2σg∫ e(H−l)β +2θ βrest,i
(where original integrals with z were separated; boundary Bβ unchanged). This includes all other true active legs; pure-low constants can be dropped conditionally.

For quartic bulk, adaptive amplified term −θ_eff u/(3σg) C_i combines as
  −u/3∫ e(H−l)φ³ −θu/(3σg) C_i.
Here φ=z+H+l. Exact polynomial
 (H−l)(z+H+l)³
 = H⁴+2lH³−2l³H−l⁴
 +3z(H³+lH²−l²H−l³)
 +3z²(H²−l²)+z³(H−l).
Thus gain absorption restores scalar −u z² h, and amplified C_i contains 3z h giving −θu z/(σg) h. All pure-low known terms and ∫e H=0 may be removed. In exchange for global scalar coercivity there is a reintroduced nonconstant mixed term −u z∫e l H², but the full l² H² bulk remains exactly canceled. Other cubic/linear mixed terms retained; cannot claim quartic cancellation total.

## 3. Exact Riccati with no cutoff and actual remaining coefficient

Let R_rem contain all remaining bulk, boundary and −2(1−θ)R_K after subtracting scalar pieces and low-known constants. Then true stationary conditional covariance identity with observable h:
  E[κ_eff Varπ h]+¼ E||a−2ζ||²
   = EΓ_H(h)+E||ζ||²+E Covπ(h,R_rem),
  κ_eff=κθ+u z²+θu z/(σg).
Cf. prior Riccati proof, shift ζ measurable given low history, so no stochastic derivative of ζ enters this algebraic completed square: NOT using stochastic test h+ζ·X. Exact sign: −¼||a||²+ζ·a=−¼||a−2ζ||²+||ζ||². Cost E||ζ||²≤C(E Z_L+g^-2)=O(R) and EΓ(h)≤CR. Choose θ=1/4, κθ≥11.5 R², κ_eff≥11.5R²−uθ²/(4g²)≥7.1597222 R² uniformly, by completing square in z (independent of unknown sign or event). This proves no rare radial cutoff needed for the selected scalar mass. It does not prove O(R^-1) conditional variance: signed R_rem still needs O(R) or absorbable fraction.

Possible next step: use actual conditional mean z known, C_i residual terms with one l transfer. The reintroduced z l H² is simpler than arbitrary l² H² but no sign for indefinite charge. Pure cubic z H³ combines with fixed amplified C_i^HHH to coefficient −u(z+θ/(3σg))∫e H³; again true conditional signed covariance needed. Low³ high term only vanishes when low support sums not reaching H, not original whole low complement. Active remainder contains Hβ and lβ cross; cannot remove without actual boundary/triad covariance. Thus advancement is exact gain adaptation and restored unconditional coercivity, not full physical Jp or Gate D pass. No acquisitions.
