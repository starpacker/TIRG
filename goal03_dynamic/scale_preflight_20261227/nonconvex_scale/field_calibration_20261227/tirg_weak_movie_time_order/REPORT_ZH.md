# 原固定工程帧距与临界时间重标：weak pure J² 的短时阶数必须独立证明

此前 exact fixed five-frame reference rank 证明不能靠单一 λ 同时抵消多个 lag；但真正 Gate D 要 critical ratio, not finite-box exact zero. 若原工程 h=.004 在真实临界动力学时间单位中趋于0，可能凭**时间响应阶数不同**取得额外正幂。这里给 exact reference coefficients 和 actual necessary slope criterion；不是改 h 或改门槛。

## 1. True passive finite-u weak slope (actual formula)

For actual real stationary diffusion and distinct measured Fourier power tests f,g (center as wanted), signed covariance F(h)=Eρ[f P_hg−gP_hf]; true current v=drift−D∇logρ, reversible/skew split gives
 F'(0+)=2Eρ[f v·∇g]=Eρ[v·(f∇g−g∇f)].
Noise independent across distinct modes doesn't alter cross-power antisym moment.

At true passive μ, weak physical J vertex VJ, static score sJ, first solenoidal jJ=VJ−D∇sJ. Actual second probability-current coefficient in once-perturbed stationary weak family is Π_sol^μ(sJ VJ)=Π_sol^μ(sJ jJ) because D sJ∇sJ is gradient. Pure J² short-lag slope
 **a1_JJ=〈sJ jJ,Π_sol^μ(f∇g−g∇f)〉.**
Independent λ gradient Vλ with score sλ=C/D and vλ=0, mixed slope
 **a1_Jp (bare λ chart)=〈sλ jJ,Π_sol^μ(f∇g−g∇f)〉.**
If static physical H/r compensating gradients are present, replace relevant s by true calibrated score; not chosen by arrow. These are exact actual finite-u slope conditions, not Gaussian. Equivalently A=−L_pass, Q=f L_pass g−g L_pass f, solve w=A^-1 Q (mean0); because disjoint power gradients orthogonal, divμ(f∇g−g∇f)=Q/D. The current pairing of gradient correction may be written with actual finite-R Poisson solution, no uniform gap claim. Neither stationary p scalar nor full KL at one r determines sign of a1_JJ. Need actual uniformly normalized slope and Taylor remainder to exploit short effective lag.

## 2. Exact Gaussian reference time Taylor, no extrapolated finite difference

From already verified nonzero triad and zero-mediated exact OU kernels, expand lag τ symbolically. exp(−qτ) coefficient (−q)^d/d!, two-rate convolution coefficient for d≥1 is (−1)^{d−1}Σ_{j=0}^{d−1}a^j b^{d−1−j}/d!, and three-rate analogous for d≥2. All are rational at m=2.974 and matched decimal anchor, no new physical sample. verify.py + LEDGER.json computes first four exact coefficients in τ (not derivative factorials), for pure JJ, Jλ, Jε local cubic. Representative:

|ref m=2.974|R3|R4+|
|---|---:|---:|
| JJ coefficient τ|−.0181804464|−.0229697059|
| Jλ coefficient τ|+.0164513285|+.0211225477|
| Jε coefficient τ|−.0002662704|−.0002922216|
| coefficient τ² after artificial λ cancels slope|−.0082253282|−.0068436436|
| coefficient τ³ after artificial λ+ε cancel both first two|0|−.1074514459|

Matched anchor same signs/orders: R4 JJ slope−.0232081866, Jλ+.0213520686, residual τ²−.0068780269, residual τ³−.1073692428. The exact λ slope-cancel and two gradient coefficient pairs in ledger are mathematical hypothetical; no arrow-selected physical parameter. Thus absent special physical cancellation, reference JJ and Jλ both first-time order. If slope canceled one can gain an extra τ, but static calibration alone did not require this. R3 triple rank2 reference can cancel multiple temporal orders; R4 gains third independent channel. Raw fixed-window coefficient and short-time coefficients correspond to same OU stationary moment; not actual critical scaling.

## 3. Critical dynamic normalization and conditional criterion

Original engineering h fixed, physical time units κ² h with κ=R/3. If actual ξ∼R and dynamic τ_corr∼ξ^z, dimensionless renormalized lag δ_ξ ∼ ξ^{2−z}. For z>2 it shrinks; don't substitute fixed macroscopic lag. Suppose true dimensionless signed coefficient per physical J² begins at δ_ξ^{n_J}, per physical Jp at δ_ξ^{n_p}, with uniform coefficient nondegeneracy and remainders independent of ξ. Write physical J∼ξ^{−ω_J}, p∼ξ^{−ω_p}. Then ratio of source amplitudes:
 **(J² δ^{n_J})/(Jp δ^{n_p})∼ ξ^{ω_p−ω_J−(n_J−n_p)(z−2)}.**
If pure J decays more slowly than p, an independently proved extra temporal order might in principle compensate exponent difference; if n_J=n_p, cannot use this time normalization for extra suppression. Need actual physical eigenfield exponents, actual temporal order at original camera and uniform low time Taylor (not finite-R derivative alone). In actual strongly interacting critical family, no dynamic exponent z or uniform slope degeneracy proved here. Reference both slopes nonzero makes any automatic symmetry-based n_J>n_p claim false in general.

This gives a concrete priority: prove actual calibrated pure JJ **projected stationary current slope** suppression relative to physical Jp, then actual signed finite-window remainder; if slope persists, alternative genuine dynamic mechanism needed. No added integrations, no h change, Gate D not passed.
