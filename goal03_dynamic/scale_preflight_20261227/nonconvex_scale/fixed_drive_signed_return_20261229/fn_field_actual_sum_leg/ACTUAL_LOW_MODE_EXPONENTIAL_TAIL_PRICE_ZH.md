# Actual normalized detector exponential moment: rigorous coarse price and conditional radial threshold

Source-only original actual continuous M1 fixed-drive stationary family, no trajectories or detector changes. Audit root `tirg_actual_detector_TV_to_H_exponential/REPORT_ZH.md`: all steps hold. In particular the shifted Hermite second norm is exactly (prod_jsum_{k=0}^{alpha_j}inom{alpha_j}{k}x_j^{2k}/k!), the upper exp(2√n|x|) follows by the Bessel series; both truncation tails in the proof use true mixture, not a Gaussian latent law. The order of choosing B,δ,a0 permits any fixed desired power loss. Fixed observed dimension is essential.

## 1. Actual full radial upper; why it does not pay critical observed whitening

Use engineering normalization D=1, u=R/3, g=.02(R/3)^−1/2, |r|≤CR², H=0 (the allowed H=O(R^5/2) is also absorbable). Z=|X|², W=||φ||4. Exact X·b=−X·KX−rZ−u W⁴/6+H X0+g〈φ,|∇φ|²〉. Smooth extension Bernstein yields |g〈φ,|∇φ|²〉|≤CR^1.5 W³, absorbed into εR W⁴+CR³. Thus X·b≤CR²Z−cRZ²+CR³. For Z≥C0 R, sufficiently large fixed C0, X·b≤−c0 R Z².

True stationary Z density w(z)>0 on z>0, no radial flux: Lf(Z)=4Z f''+(2N+2X·b)f', whence
  (log w)'(z)=(N/2−1)/z+E[X·b|Z=z]/(2z).
This follows by integrating actual Fokker–Planck over a sphere and zero net stationary probability flux; smoothness and origin regularity remove integration constants. N≤C R³. Enlarging C0 again implies (log w)'≤−c1 R z for z≥z0=C0R. Integration and survival shifting give, for t≥0,
  Pr(Z>z0+t) ≤ exp(−c1 R(z0 t+t²/2)).
No passive measure, no angular symmetry assumption. For β>0, using integration of survival and completing-square,
  E exp(β Z) ≤ exp(β z0)[1+β ∫_0^∞ exp(βt−c1Rt²/2)dt]
             ≤ C exp(C β R+C β²/R).
The constants in the last bound are independent of β,R; elementary Gaussian integral plus x≤e^{x²} suffices.

For observed complex coordinate S=|X_k|² and physical whitening scale P_k (or comparable detector variance, fixed real/complex factor), S≤Z, hence
  E exp(a S/P_k) ≤ C exp(C a R/P_k+C a²/(R P_k²)).
Same bound by Hölder across fixed finitely many times/modes, using smallest P_k. Thus actual radial proof pays root all-order subpower hypothesis only in regime R/P_min=o(log R), e.g. P_min~R. Merely known true score lower P_k≥cR^-2 (prior/thermal/score.md) permits exp(C_a R³), not subpower. This is a rigorous upper, not evidence actual moment grows rapidly. For critical low camera normalization one must estimate conditional radial force rather than substitute full-field radius. Even bare all fixed moments of S/P with finite constants cannot imply this exponential claim.

## 2. Exact conditional threshold that is actually needed

Let S=|X_k|²>0, w_k(S) true stationary power density. As in fn_history_low_mode_moments, actual Lf=2S f''+(2+2Re(Xbar b_k))f'; translation-invariant marginal and no net radial flux give w'_k=−λ_k w_k, λ_k(S)=−E[Re(Xbar b_k)|S]/S. Define x=S/P, P=E S, normalized density p(x)=P w_k(Px), so p'(x)=−Λ(x)p(x), Λ=Pλ_k(Px). Fix arbitrary a>0. If there is B_R=o(log R) such that Λ(x)≥2a for all x≥B_R, then Pr(x>B_R+t)≤e^-2at and
  E exp(a x)≤2 exp(a B_R)=R^{o(1)}.
More generally if ∫_x^{x+t} Λ≥2at−C_R for x≥B_R, C_R=o(logR), the prefactor e^{C_R} remains subpower. This is sufficient, not necessary. Monotone Λ with slope or positive constant lower alone gives only exp(a x) for small a; the all-order criterion is stronger than finite fixed moments.

Physical exact λ formula (k nonzero, phase fixed by translation, X_k=t>0, y excludes ±k, all out-of-cutoff modes zero):
  λ(t²)=K_k+r+u/2[t²+E(Z_y+Re(y²)_{2k}+t Re y_{3k}|x=t)]
       +u/(6t) E[Re(y³)_k|x=t]
       −g[4K_k E Re y_{2k}+(1/t)E Re(|∇y|²)_k].
Thus an independently physical sufficient inequality is this ENTIRE signed combination ≥2a/P for t²≥PB_R. For each fixed a, it would pay actual detector all-order exponent if B_R=o(logR), matched SNR bounded/subpower only if the exact whitening variance itself used in this threshold (subpower SNR alone does not multiply exponential moments safely). The direct u t²/2 part helps but r and conditional y mass both O(R²); their cancellation and conditional phase/cubic high-high→k source are exactly unpaid. No transfer from passive conditioning, or large-ray fixed-R Kato tail constants, to R-uniform threshold. Existing true conditional score moments provide integrated absolute price and not a sign. Remainder does not vanish by translation, since all indicated harmonics are precisely charge-matched. A more convenient sufficient version is a physical bound Λ(x)≥c_R x−C_R, with c_R>0 and (2a+C_R)/c_R=o(log R) for every a; no proof for original active family.

## 3. Scope

Root Hermite result valid conditional on actual all-order normalized detector exp moments and already established target TV polynomial scale. The original physical stationary upper proved here is only coarse radial and cannot establish those conditions in general. True projected low effective mass/tail threshold requiring signed conditional mass and ordinary pair force is identified. No fixed-drive KL or Gate D advance claimed. No physical samples.
