# Same-sign true low-history filter: exact ordinary hidden-pair Riccati residual and sufficient positive-power source

This extends the actual conditional high state trace bound from same-sign filtering (companion report) specifically to the ordinary high-shell pair h_q used in the visible B stationary Ward and original C covariance. True original hard cutoff, fixed sign σ, physically driven H,L coordinates, independent Brownian noises and actual stationary path. The full low continuous history is analytically revealed only for a conditional estimate; **not** an additional camera observation. High-H drift pointwise one-sided contractive with Λ=.1R² on sufficiently thin outer shell under physical r_R/R²≥−1 (companion true theorem). No active conditional Gibbs gap is assumed.

Let π_t=Law(X_H(t)|low path X_L up to t, same sign). For hidden-only scalar f, actual filter is
 dπ f = π L_H f dt + (1/√2) Cov_π(f,b_L) · dI_t,
 with normalized innovation dI=(dX_L−π b_L dt)/√2 and L_H the instantaneous high generator at the actual current low path. Standard Kushner–Stratonovich for independent high/low noises, localized polynomial observables and finite moments. True stationary two-sided low past makes π stationary in distribution.

Ito and E conditional variance give for any scalar hidden polynomial f independent of X_L,
  d/dt E Var_π(f)= 2 E Cov_π(f,L_H f)+2 E Γ_H(f)−½ E ||Cov_π(f,b_L)||².
The conditional state trace specialization yields rigorous Λ E Vartrace(H)+¼E||Cov_π(H,b_L)||_HS²≤m_H as companion; here use actual quadratic nonzero charge.

Let h_q real/imaginary part of ∫e_−q φ_H² for fixed nonzero q, H thin shell. Exact original L_H h_q=−κ h_q+R_q with κ=18R²+2r_R (≥16R² under envelope), all actual kinetic shell variation and nonlinear active/quartic/low feedback in R_q. This is exact analytic decomposition, no approximation of shell kinetic spread. Diffusion trace in nonzero q vanishes for complete Fourier pairs, but Γ_H(h_q)² not zero; we use Γ_H(h_q)=|∇_Hh_q|² and E≤C R by actual full radial moments.

At stationary low-history filter,
  **κ E Var_π(h_q)+¼ E||Cov_π(h_q,b_L)||²
       = E Γ_H(h_q)+E Cov_π(h_q,R_q).**
This is a concrete true physical residual condition: if actual same-sign joint covariance correction E Cov_π(h_q,R_q) ≤ C R (or ≤ θ κ E Var h_q+C R with θ<1), then **E conditional Var(h_q)=O(R^-1)** and actual high-pair/low-drift innovation covariance L²≤O(R^1/2). It would greatly improve ordinary high pair conditional mean-square and give a real directional high suppression. But the full residual contains nonlocal quartic mixed terms; pointwise high vector contraction does not by itself sign this quadratic-observable covariance, particularly h_q indefinite. It cannot be declared paid by the high state trace inequality or by passive Gibbs BL. This formula localizes needed actual same-sign residual without a hidden sign mixture.

For a reached F_t=P_{T−t}g on full state, same low filter has additional gain from the direct low derivative:
  innovation coefficient [Cov_π(F_t,b_L)+2π∇_L F_t]/√2.
For two such actual reached F_t,G_t, conditional covariance evolution follows polarization:
  d E Cov_π(F_t,G_t)/dt = 2E Γ(F_t,G_t)
          −½E〈Cov_π(F_t,b_L)+2π∇_L F_t, Cov_π(G_t,b_L)+2π∇_L G_t〉.
Thus it is a **joint** conditional gradient/physical drift innovation, not a fee on raw b_L covariance independent of observed prediction. If both terminal tests are low measurable, integrate exact identity to express gain cross budget in their true variance. To relate to original noisy-cut C_o one must also pay between-low-history conditional means, not swap a stronger conditioning for actual camera. These are explicit actual conditional equations/criterion, not proof of same-sign high pair variance order, full Jp or Gate D. No new acquisitions.
