# Exact sign-definite bare primitive in actual finite-gap imbalance mass insertion

Independent audit of `tirg_actual_imbalance_finite_gap_signed_mass/REPORT_ZH.md` and `tirg_actual_imbalance_double_operator/REPORT_ZH.md` PASS. The exact actual variable-multiplication B² cancellation 27·252=108·63, 27·216=108·54 verifies; constant mass transfer numerator 2916g μ, not assumed valid for random μ. Concatenated physical kernel derivative −½ e^{s(L−3μ/2)}(μ G_{τ−s}), actual integration by parts sign −54g correct. Original sharp cutoff R≥4, fixed h=.004, all true residuals retained. No physical acquisitions.

## 1. Closed primitive and sign, all τ

As in root report, A_x=[[-63,27],[27,-63]], A_z=[[-126,−54],[−54,−126]], C=g[[108,0],[252,216]]. Eigenrates of x block36,90 and z block72,180. For t=τ−s, the bare cross return kernel is

k(τ−s,s)/g = e^(−36τ)[−36 e^(−36s)+144e^(−144s)] + e^(−90τ)[−18 e^(18s)−90e^(−90s)].

Integrating from s=0 gives
 K_τ(s)/g=e^(−36τ)(e^(−36s)−e^(−144s))+e^(−90τ)(e^(−90s)−e^(18s))
 = **e^(−36(τ+s))(1−e^(−108s))(1−e^(−54(τ−s))).**

For τ≥0, endpoints zero; every factor strictly positive for 0<s<τ. Thus K sign is g throughout, no residual oscillatory kinetic sign; define k0=K/g, 0≤k0≤5832 s(τ−s). This follows exact from original dispersion, not a generic two-mode response. In particular ∫₀^τ k(τ−s,s)ds=0 exactly.

## 2. Exact actual signed weighted mass insertion

Let μ(X)=2r+V(X), V≥0, B0=SbSc≥0 and G_t=e^{t(L−μ)}1. At each fixed box, μ bounded below, true Feynman-Kac finite even if μ negative. Then isolated direct return into D at original h:

I_D(h)=−54g²∫₀ʰ dτ P_{h−τ}[B0 ∫₀^τ k0(τ,s)e^{s(L−3μ/2)}(μ G_{τ−s}) ds].

For actual nonnegative outer test W this is exactly

−54g²∫₀ʰ∫₀^τ k0(τ,s) Eρ[W(X0) B0(X_{h−τ}) μ(X_{h−τ+s}) exp(−(3/2)∫_{h−τ}^{h−τ+s} μ(X_v)dv−∫_{h−τ+s}^h μ(X_v)dv)] ds dτ.

True stationary sign arm and original full P, path conditional Feynman-Kac; no product of expectation or replacing μ by average. When μ≥0 pointwise, I_D≤0 pointwise and for W≥0 paired ≤0; if μ≤0, reverse sign. In actual critical family μ may change sign (r negative or compensated), so no sign conclusion from positive high shell alone. This exact expression isolates **one signed critical-mass insertion with a positive bare kernel**. The unknown is its true weighted expectation, possibly much different from unweighted E μ due to future tilt and conditional correlation. All other radial W arm and true residual/current feedback still required for measured F_bc. No full Jp or Gate D pass.
