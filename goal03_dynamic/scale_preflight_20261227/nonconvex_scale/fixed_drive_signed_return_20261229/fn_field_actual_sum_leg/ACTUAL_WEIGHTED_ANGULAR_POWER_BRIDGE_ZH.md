# Actual fixed-drive M1 weighted angular two-power response: exact radial-message feedback

Audit `tirg_actual_power_ratio_mass_free/REPORT_ZH.md` PASS. Original normalized real Fourier pairs, S_i=(q_{i,c}²+q_{i,s}²)/2, Γ(S_i,S_i)=2S_i at D=1, cross zero. W=Sb+Sc, R=Sb/W. Exact Γ(W,R)=0, Γ(R,R)=2R(1−R)/W. Common power mass μ_c cancels in LR, no positivity assumed. Active angular directions 36g(8−13R)Z_+/W and 36g(2−R)Z_-/W, true kinetic difference and every other term retained. Original actual stationary positive or negative sign arm, no new samples.

## 1. Finite-h actual signed two-power response with symmetric radial weight

F(h)=E[Sb(0)Sc(h)−Sc(0)Sb(h)]=E[W0 Wh (R0−Rh)], original h=.004. For true full stationary P_t and P_t†, define future/past radial prediction messages w_t=P_{h-t}W, l_t=P_t†W. Then
 F(h)=〈W,R P_h W−P_h(W R)〉.
Differentiate P_t(w_t R): since ∂_t w_t=−Lw_t and product rule, derivative P_t(w_t LR+2Γ(w_t,R)). Integrate exact original h:

**F(h)=−∫₀ʰ Eρ[l_t w_t LR+2l_t Γ(w_t,R)]dt.**

This is equivalently the true forward Doob path measure with terminal weight W_h and initial W0; no power Markov assumption. On reversing all frame times, F^rev=−F, with P and P† swapped. Apply same identity to reverse and change t↦h−t, then average forward minus reverse:

**F(h)=−∫₀ʰ Eρ[l_t w_t T R + l_t Γ(w_t,R)−w_t Γ(l_t,R)]dt, T=(L−L†)/2.**

This is the actual signed conditional angular current plus the difference of radial prediction message gradients. Under normalized radial size bias the intermediate state density ∝ρ l_t w_t (normalizer E W0 Wh independent of t), and exactly the same conditional bridge J_t=v+∇log w_t−∇log l_t gives d/dt E_{μ_t}R=E_{μ_t}J_t·∇R. Common radial drift removed even under this true weighted angular path derivative; radial feedback still in w,l. No unrelated norm or changed detector used.

For noisy observed original power pair, same algebraic R/W endpoint identity but latent messages use conditional expected *observed endpoint W or WR*; if detector independent and isotropic, see below. One cannot substitute arbitrary noisy ratio into latent generator directly.

## 2. Nonradial part of actual radial prediction is the precise feedback

Let w̄_t(W)=Eρ[w_t|W], l̄_t analogous (radial scalar only). Since Γ(W,R)=0 identically, in the differentiable/localized domain Γ(w̄_t(W),R)=Γ(l̄_t(W),R)=0. Equivalently derivative along angular coordinate annihilates any W-only function, even if its radial derivative only weak. Thus true message-gradient difference can be written using w_t−w̄_t, l_t−l̄_t, not full radial message norm. This eliminates arbitrary radial component whether or not original bare mass is canceled by high thermal mass. It does not give size of the nonradial actual propagation. In forward formula, insert exact angular drift from previous report to get direct hidden sum contribution −36g∫ Eρ[l_t w_t (8−13R) Z_+/W]dt, visible difference −36g∫ Eρ[l_t w_t (2−R) Z_-/W]dt, plus actual noncommon kinetic/diffusion/quartic/other active and message term. |Z_+|/W≤|X_k|√(R(1−R)), phase neutral. No symmetry makes sign or magnitude of this joint angular term vanish. At actual fixed h, l,w depend hidden modes and R, so conditioning cannot replace the product by separate means.

## 3. Domain and detector boundary

Use R_ε=Sb/(W+ε) to justify identities first and pass to R. Fixed R smooth positive density, four real visible coordinates, gives local E W^{-p}<∞ for p<2 under polynomial tail; derivation uses localization and exact radial inverse moment bounds as needed. ∇R has norm²≤C/W; LR terms singular at most W^-1 times polynomial full state. The R_ε diffusion quotient residual is bounded by C/W for W>0 and converges to exact LR; common radial drift residual bounded by polynomial μ_c times bounded factors. l,w have all fixed Lp moments by stationary contractions and polynomial stationary tails. Hölder with p<2 for LR and W^-1, higher moments l,w, dominated convergence. Gradient term can localize using energy ∫||∇P_t W||² and corresponding adjoint ≤||W||²/2; l²/W and w²/W integrability by Hölder with W^-p, p<2. These are fixed-R domain estimates only, no R-uniform inverse low amplitude beyond prior bounds.

For independent centered detector Gaussian noise at distinct frame times, conditional expected noisy power of each real orthonormal pair is S_i+ν_i (ν_i is mean noise power in actual convention), so antisymmetric lag product expectation of raw noisy powers differs from latent F by single-frame expectation differences that vanish by stationarity. Thus raw measured two-power antisym expectation equals latent F, whenever detector mean additive trace is constant and independent by frame. The endpoint radial size bias for noisy ratio is not the latent one; equality holds for the antisymmetric polynomial expectation as just proved, not its full conditional score/KL or normalized ratio distribution. Original detector already defined, no substitutions or new data.

No uniform Jp relative upper derived. Need actual joint weighted T R and nonradial predicted angular-gradient feedback in original critical family. This is a genuine physical common radial mass cancellation and exact remaining signed term, not Gate D pass.
