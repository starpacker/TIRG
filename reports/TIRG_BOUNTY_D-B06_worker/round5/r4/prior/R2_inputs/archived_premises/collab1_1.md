# Sharper direct common-film hidden row identity: no Gaussian derivative needed

This strengthens MARKED_HIDDEN_ROW_TRANSFER.md for the directly B-visible hidden A leg q=-c_B. Frozen shared a,b channel equivalence is verified in FROZEN_SHARED_DETECTOR_PROVENANCE.md. Use the same actual path with common a,b detector draws, independent A/B-exclusive readout noise, and the actual original sign-arm mixture. This is a mathematical coupling of existing original instrument laws, not simultaneous new physical cameras.

Let Y_S denote the original shared a,b movie (or corresponding prefix), Y_B its B extension including the original q readout. Let U_B=E[sigma|Y_B], W_B=E[sigma epsilon|Y_B] if using the original four-arm drive/playback convention; epsilon is playback orientation. Define p_B²=E U_B², J_B²=E W_B². Fix an exposure q-component. Let X_q^phys be the original latent physical signal and Y_q^phys=X_q^phys+N_q^phys its raw B reading, with independent zero-mean actual detector noise.

The key simplification is exact:

F_S := E[sigma X_q^phys | Y_S]
     = E[sigma Y_q^phys |Y_S]
     = E[Y_q^phys U_B |Y_S].                              (1)

The noise term vanishes because B-exclusive noise is independent of sigma and the same original shared readout. The last equality is the tower for the actual original B full movie containing Y_S and Y_q^phys. If conjugate mode, conjugate accordingly. No differentiation or inversion of noisy data, no latent enlarged conditioning, and no comparison denominator. This applies to full common prefix and the originally recorded q-exposure even when conditioning on future shared frames. It is not a claim for F_A itself.

Original drive reversal R=-half x translation leaves all A and shared coordinates invariant, flips B's third leg, changes sigma sign, and leaves epsilon unchanged. Independent circular detector noises preserve the joint symmetry. Therefore E[sigma|Y_S]=0 and E[U_B|Y_S]=0. Hence (1) can be strengthened to

F_S=E[(Y_q^phys-E[Y_q^phys|Y_S]) U_B |Y_S].                (2)

This is an exact conditional covariance, not a signed derivative bound. Consequences:

||F_S||² <= E[ Var(Y_q^phys|Y_S) E[U_B²|Y_S] ],
||F_S||₂ <= ||Y_q^phys-E[Y_q^phys|Y_S]||_{2k} p_B^{1-1/k}     for k>1.

If the genuine normalized conditional variance is uniformly bounded by physical C, the first directly pays C p_B² without any exponent loss. Otherwise actual fixed physical radial moments plus the true physical detector scale give the second subpower form if that scale is subpower and p_B has an independent finite-power lower. The existing Gaussian derivative route remains useful for full B-conditioned signed signals and factors involving the shared latent rather than its noisy readout, but is unnecessary for this common projection. This substantially simplifies the payment of a true A hidden Hodge component.

Generalization: for a polynomial P of only B-exclusive latent Gaussian readout components, let P^unbiased be its Gaussian Hermite-deconvolved polynomial in those readouts, E[P^unbiased(Y)|latent]=P(latent). Since these detector noises are independent of Y_S and sigma conditional on the path, E[sigma P(latent)|Y_S]=E[U_B P^unbiased(Y_B)|Y_S]. This can recover charge-compatible higher powers of the exclusive c_B leg without differentiating the joint observed density. Mixed factors in the *shared latent* modes cannot be replaced this way under conditioning on their noisy readouts: their detector noise is not independent of Y_S. Use the earlier derivative method and pay the conditional residual if needed.

## Exact parity cancellation of a single B odd mark against A/shared functions

In the same real joint A/B film coupling, R leaves Y_A as well as Y_S unchanged, and maps Y_B to its B-third-leg sign flip. Thus U_B and W_B transform as odd scalars. Consequently

E[U_B|Y_A]=E[W_B|Y_A]=0,
E[U_B|Y_S]=E[W_B|Y_S]=0.

For every integrable **A-observable-only** factor F(Y_A), E[W_B F(Y_A)]=E[U_B F(Y_A)]=0. This includes F_A=E[sigma X_q^phys|Y_A], and its shared portion F_S: sigma X_q^phys is R-even. Therefore a single W_B times such an even hidden-row coefficient cannot supply a nonzero Jp effect by itself. A second actual odd factor or the product U_B W_B can be R-even and survives the symmetry test. If the reached history/current contains extra hidden odd legs, conditional A-only cancellation cannot be applied until that dependence is accounted; the result is not a claim that the physical Jp contribution vanishes.

The previous residual R_A=E[sigma X_q|Y_A]-F_S and its exact original A-only Gaussian covariance bridge still need the actual critical estimate. Other hidden q charge proxies, true projected-current residual, non-gradient reached innovation and even unmarked J² competitors remain. No gate change.

