# Actual weak movie Gram matrices via original Gaussian detector reveal: exact measured covariance energies and source split

Original true finite-R passive interacting trajectory at the original five h=.004 exposures, with original independent Gaussian detector noise. This realizes the Gram quotient of tirg_actual_weak_movie_generalized_gram/REPORT_ZH.md as actual observed score energies. The Gaussian reveal below is an exact representation of the same detector likelihood, not extra camera readouts or a different physical experiment.

Let score variables on the full reference path be S_e^i (two physical static directions i=λ,J), S_o^J the pure-J time-odd current score, and M_i=S_e^i S_o^J+Q_o^i the exact weak second direction path variable including stationary endpoint q. All are centered under passive law and square-integrable at fixed finite R in the true score response domain. Camera projections u_i=E[S_e^i|B], w=E[S_o^J|B], k_i=E[M_i|A]. We want actual observed Grams G_ij=E u_i u_j, D=E w², C_ij=E k_i k_j at the fixed original movie; raw global latent energies alone do not certify them.

## 1. Exact detector reveal with finite-time covariance innovation

Whiten a single original frame by its actual Gaussian noise covariance: Y_j=X_j+ε_j (X_j is true whitened physical readout for the selected camera, not whole field). Conditional on latent path, independent channel dZ_{j,t}=X_j dt+dB_{j,t} for t∈[0,1] has terminal Z_{j,1} exactly Y_j in law; Brownian bridge given endpoint is independent of latent path and other exposures. Sequentially reveal five independent channel paths, denoting ℒ_{j,t}^{obs} the completed previous endpoints plus current path. This produces exactly the original movie posterior at t=1 of final frame. For any fixed square-integrable latent path statistic M,
  d E[M|ℒ_{j,t}^{obs}]=γ_{M,j,t}·dI_{j,t},
  γ_{M,j,t}=Cov(M,X_j|ℒ_{j,t}^{obs}),
where I=Z−∫E[X_j|obs]dt is the whitened observation innovation. This is the exact static Gaussian likelihood martingale/filter equation with actual prior path measure; it does not use the physical low-history filter, and positivity/integrability can be localized.

For centered M,N, exact measured covariance energy
  **E[E(M|movie)E(N|movie)]
      =Σ_{j=0}^4∫₀¹ E[γ_{M,j,t}·γ_{N,j,t}]dt.**
Therefore the actual static B matrix G, dynamic B D and A second C in the generalized quotient are exactly their appropriate 2×2, scalar, 2×2 sums with M=S_e^i, S_o^J, M_i respectively and their original camera readouts. No full latent or hidden-information norm is substituted for measured one. First-frame contribution of G gives independent true static rank lower; D,C fixed-gap contributions remain to evaluate.

## 2. Exact second-arrow conditional source split

For each actual observed reveal cut, write ˆS_i=E[S_e^i|obs], ˆW=E[S_o^J|obs] and centered δS_i,δW. Then
  **γ_{M_i}=ˆS_i γ_{S_o}
      +ˆW γ_{S_e^i}
      +Cov(δS_i δW,X_j|obs)+Cov(Q_o^i,X_j|obs).**
This is an exact vector source identity in the original detector history, retaining the cross conditional covariance and actual endpoint score. A matrix upper on C compatible with D G must bound the combined third centered and endpoint terms, not replace them by product of conditional static/dynamic scores. The first two also require proper joint weighted gain norms, not merely unconditional G,D because the weak score variables can be unbounded. The real finite-drive bounded-label H¹ and fast high return reductions address specified physical insertions, but do not provide all of these measured covariance energies. This formula precisely identifies the original measured block, including what a successful actual conditional propagation theorem would need to control at fixed frames. It can be used with signed spectral weak finite-gap estimates or actual protected posterior-cell moment certificates, if available.

No additional measurements, sampling, sign-label redefinition, or new time spacings. It is an exact weak coefficient representation at the true fixed-frame geometry, not a quantitative critical upper/lower or a finite-g proof. Gate D remains open.
