# Original fixed-drive M1: joint sum/difference triad source cancellation and true common-killed finite-gap transfer

Original fixed drive +gPβ convention, β=9|∇φ|², K=9|k|², u=R/3, other physical signs reverse consistently. b=(1,1,0), c=(1,2,0), d=c−b=(0,1,0), k=b+c=(2,3,0) retained R≥4. True actual stationary arm, all remaining Fourier legs and quartic interactions retained. This is actual finite-drive algebra, not Gaussian or weak response.

Write Z_+=Re(X_k barX_b barX_c), Z_−=Re(X_d X_b barX_c). The direct active triad contributions in original physical generator, verified by differentiating the three product factors (distinct charges have zero cross Itô term), are
 (L Z_+)_triad=18g[8 S_c S_k+5 S_b S_k−3 S_b S_c],
 (L Z_−)_triad=18g[2 S_c S_d−S_b S_d+3 S_b S_c].
Kinetic sums exactly K_b+K_c+K_k=180, K_b+K_c+K_d=72. Define Z_Σ=Z_++Z_−, Z_Δ=Z_+−Z_−, vector Z=(Z_Σ,Z_Δ).
Then **the direct common observed product S_b S_c cancels identically in L Z_Σ** and appears only in L Z_Δ with coefficient −108g. In particular this is different from subtracting the normal-form triads, whose common coordinate shift adds in their sum. Here physical generator and signs produce a genuine joint dynamical source cancellation.

Let A0=[[126,54],[54,126]] be constant kinetic mixing matrix. Let V3=3V/2≥0 be common high-quartic damping for the three amplitude factors, where V=uΣ_H S_p common power mass term used by previous proof. H disjoint fixed b,c,d,k; all exact other effects (bare r including any negative value, all quartic non-common terms, other active triangles) retained. Then
 **L Z=−A0 Z−V3 Z+R(X)+[0,−108g S_b S_c]^T.**
R includes both explicit remaining direct terms 18g[8S_cS_k+5S_bS_k±(2S_cS_d−S_bS_d)] and −3r Z, plus genuine remaining nonlinear/other cutoff terms. No assertion R small. Exact by subtraction even if common high scalar term choice differs; all residual retained.

## 2. True finite-time common-killed vector identity

Let G_t=P_t^{L−V3}1≥0≤1, original full nonreversible state and original frame interval. For actual vector function Z, variation of constants with matrix A0 commuting with scalar G_t:
 **P_h Z=e^{-hA0} G_h Z+
 ∫₀ʰ P_{h-t}[e^{-tA0}{ G_t(R+(0,−108g S_b S_c)^T)+2∇G_t·∇Z }]dt.**
Proof compute (∂_t−L)(e^{-tA0}G_t Z); kinetic and common mass cancel exactly in difference; Duhamel on true P. No stochastic integral with future weight or replacing the full generator by frozen shell. No division by actual negative bare mass.

Since e^{-tA0}=e^{-126t}[[cosh54t,−sinh54t],[−sinh54t,cosh54t]], the explicit direct observed product's contribution into sum component at actual h is
 **+108g ∫₀ʰ e^{-126t}sinh(54t) P_{h-t}[G_t S_b S_c]dt.**
For positive g, this isolated direct term is pointwise nonnegative in true generator (P positive, G≥0); it is not all P_h Z_Σ. Its coefficient has an extra finite time factor: e^{-126t}sinh54t≤54 t, so for bounded physical test W its pairing magnitude ≤108|g|·54 h²/2 ·||W||∞ E S_b S_c (actual stationary). At h=.004 this is explicit attenuation relative to bare h force scale, independent of unbounded high rate and no bare r positivity assumption. For nh≤.016 analogous bound. This factor is h not a critical R^-power; do NOT call it Jp suppression.

The actual sum response in earlier curl relation depends on Z_Σ; this shows direct observed quadratic forcing is transferred only via difference channel kinetic mixing, not directly. But residual initial Z, hidden feedback S_k/S_d, true common mass gradient term and R may be equally important or cancel it. In particular the previous visible product correction and normal-form shared g² term cannot simply be discarded; this identity locates a real extra finite-time suppression of its source while retaining exact joint propagation.

No proof of normalized pJ across R, no weak-to-fixed extrapolation, no new physical integrations or Gate D PASS.
