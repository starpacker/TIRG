# Actual high-pair filtering: absorb kinetic cross source in innovation square, and complete zero-mode mass square pointwise

This advances the same-sign true low-history Riccati residual for a fixed nonzero low Fourier coordinate i. Filtering is analytical conditioning on original actual continuous low history, not adding camera observations. Full original high/low dynamics, fixed physical σg, u=R/3, g²=.0012/R. Choose safe thin outer shell and bare envelope r≥−R² as in true tangent theorem. Low includes zero mode X0.

Let h_i=P_i φ_H² real sine/cos coefficient, K*=9R², R_K=P_i(φ_H Kφ_H)−K* h_i. For nonzero i the state diffusion trace in L_H h_i at fixed low cancels by complete Fourier pairs. Exact
  L_H h_i=−(2r+2K*) h_i−2 R_K+R_NL,
  R_NL=−(u/3)P_i[φ_H P_Hφ³]+2σg P_i[φ_H P_Hβ].
Physical gradient-product identity gives β_HH,i=(K*−K_i/2)h_i+R_K. True low-coordinate drift
 b_i=−(K_i+r)X_i−u C_i/6+σg[(K*−K_i/2)h_i+R_K+β_rest,i],
 C_i=P_i φ³.

## 1. Signed gain-square absorption
Substitute fraction θ of R_K for b_i using actual drift, keep all residuals:
  **L_H h_i=−κθ h_i−(2θ/(σg)) b_i+Rθ + L-known constant,**
  κθ=2r+2(1−θ)K*+θ K_i,
  Rθ=−2(1−θ)R_K+R_NL−θ u C_i/(3σg)+2θ β_rest,i.
The constant −2θ(K_i+r)X_i/(σg) is known under actual low-history conditioning, so conditional covariance with h_i zero. No generator replacement.

For true stationary same-sign filter π, gain C=Cov_π(h_i,b_L). Actual Riccati gives
  κθ E Varπ(h_i)+¼ E||C||²=E Γ_H(h_i)−(2θ/(σg)) E C_i^gain+E Covπ(h_i,Rθ).
Complete real gain square:
  **κθ E Varπ(h_i)+¼ E||C+(4θ/(σg)) e_i||²
      = E Γ_H(h_i)+4θ²/g²+E Covπ(h_i,Rθ).**
True signed covariance of kinetic source with actual low drift absorbed exactly; its cost 4θ²/g²=O(R), not O(R²) mass norm. Equivalent augmented observable h_i+(2θ/(σg))X_i, same conditional variance (X_i known); low innovation gains gain direct derivative shift exactly.

## 2. Zero-mode mass can be included in positive pointwise coercivity regardless its sign
Write φ=φ_L+φ_H, low includes X0. P_H φ³ contains 3P_H(φ_L² φ_H), whose scalar zero-charge part is 3 Z_L φ_H, Z_L=∫φ_L²≥X0². Thus R_NL contains **−u Z_L h_i** exactly. In C_i=P_i φ³, the mixed H² term contains **3 X0 h_i** exactly, hence Rθ amplified term contains −θ u X0/(σg) h_i. Both X0 and Z_L are deterministic given actual low path. Remove from Rθ, retaining exact Rθ,rem. Then coefficient under conditional variance becomes
  κ_eff(X_L)=κθ+u Z_L+θ u X0/(σg)
       =κθ+u(Z_L−X0²)+u[X0+θ/(2σg)]²−u θ²/(4g²).
Choose θ=1/4 (constant analytic split, no physical change). Under r≥−R²,
  κθ≥(−2+2·(3/4)·9)R²=11.5R² (plus K_i/4).
  u θ²/(4g²)=(2500/9)R²/64=625R²/144≈4.3402777778R².
  **κ_eff(X_L)≥1031R²/144≈7.15972222 R² pointwise regardless of physical zero-mode sign.**
Therefore exact stationary equation
  **E[κ_eff(X_L) Varπ(h_i)] +¼ E||C+(1/(σg)) e_i||²
    = E Γ_H(h_i)+(1/(4g²))+E Covπ(h_i,Rθ,rem).**
First RHS term O(R) from true radial moments and second=(625/3)R≈208.333R, both paid. Thus if remaining signed covariance ≤CR (or small fraction of first LHS plus CR), true expected conditional Var(h_i)=O(R^-1) and gain squared O(R). No single-frame magnetization concentration, new field calibration, or assumed sign of X0 used.

## 3. Remaining physical directional quartic debt
Rθ,rem includes nonzero-charge low-field mixed pairs, high cubic, active other legs and residual kinetic shell spread. Full augmented quartic force equals −∇U4·∇(h_i+2θX_i/(σg)); quartic Hessian PSD controls vector contraction but not indefinite directional quadratic covariance automatically. For zero-charge scalar part A_L=(u/2) Z_L I, positivity is exactly exploited above. For full high tensor Q_H=H H^T, actual conditional linear mixed force from −(u/2)P_H M_{φ_L²}P_H H is −A_L Q_H−Q_H A_L with A_L PSD. Its aggregate Frobenius covariance sum =−2Eπ tr[A_L(Q_H−π Q_H)^2]≤0. For specific h_i=Tr(M_i Q_H), conditional covariance instead −Eπ[〈M_i,δQ〉〈A_L M_i+M_i A_L,δQ〉], not sign-definite unless charge direction invariant. Nonconstant low background couples charges; cannot inherit aggregate positivity without actual cross covariance. This is the physical remaining obstacle, not a missing scalar mass sign. The filter conditions on true continuous full low history, not the original noisy B cut; between-history means still unpaid even if this conditional variance eventually bounded.

This is a concrete true physical source reduction with exact positive conditional scalar mass and gain absorption; no claim all quartic feedback or full critical Jp solved. No new data, Gate D unchanged.
