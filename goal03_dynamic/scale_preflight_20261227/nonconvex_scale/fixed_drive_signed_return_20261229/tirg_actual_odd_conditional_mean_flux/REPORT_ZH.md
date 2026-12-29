# Actual hidden odd mean conditioned on original even field: exact stationary mean/flux equation and normal-form compensation

Original M1, fixed actual σg=a, original E/O parity and true stationary ρσ. ψ all parity-even physical coordinates (A/common subset), χ parity-odd (including B third e and hidden d). Conditioning on full original ψ is analytical; no new camera and not same as actual noisy detector. Neither full conditional process nor ψ marginal is assumed Markov.

Define true marginal ρ_E(ψ), bbar_E=E[b_E|ψ], and the instantaneous marginal generator on tests ℒ_m=Δ_ψ+bbar_E·∇_ψ. It is stationary with respect to ρ_E by original generator projection. ℒ_m† denotes only its stationary formal adjoint in this identity (not actual multi-time ψ reverse). Let m(ψ)=E[χ|ψ] and matrix flux C(ψ)=Cov(χ,b_E|ψ), with odd coordinate rows and even coordinate columns. The full physical noises of χ and ψ are orthogonal.

## 1. Exact conditional hidden mean stationarity, retaining feedback

Apply actual stationarity to each component χ_i f(ψ). No mixed noise term. Thus
  0=E_{ρ_E}[f E[b_{O,i}|ψ]+m_i ℒ_m f+C_i·∇f].
After true marginal weighted divergence,
  **ℒ_m† m = −E[b_O|ψ]+div_{ρ_E} C.**
Using actual drifts,
  E[b_O|ψ]=−(K_O+r)m−(u/6)P_O(E[χ³|ψ]+3ψ²m)
              +a P_O(|∇ψ|²+E[|∇χ|²|ψ]),
  C=−(u/2)Cov(χ,P_E[χ² ψ]|ψ)
       +2a Cov(χ,P_E[∇χ·∇ψ]|ψ).
The known kinetic/mass and ψ³ terms of b_E disappear from C exactly. This is a source-specific closure equation: active-visible pair ψ² source, actual odd self response, and thermal/active conditional flux. It is not legal to replace ℒ_m† by the actual observed movie semigroup or to set C=0 on a clamped Gibbs argument.

For original b,c, conditional means m_e,m_d (charges e=c−b, d=b+c) enter exact marginal E active drift 2a P_E(∇m·∇ψ) and thus original conditional current curl. Under R exchanging sign, m changes sign while ψ fixed. At ψ=0 translation gives m_q(0)=0 for q≠0; ψ→−ψ translation gives first derivative zero. Its finite-R quadratic response, whenever true score Hessian differentiability holds, is
  ∂_{jk} m_q(0)=Cov_{χ|0}(χ_q,−U_{jk}(0,χ)+ℓ_{jk}(0,χ)),
with ℓ=logρσ+U. Nonzero charge selection only matching q=p_j+p_k (real sine/cos combines signs). Thus same hidden mean tensor needed by the original even curl ledger has an exact physical equation and a conditional score representation; neither fixes its sign.

## 2. Exact odd normal-form mean and diffusion flux

Take actual odd observable z=χ+(a/2)P_O(ψ²+χ²), the odd projection of global V. Let zbar=E[z|ψ]=m+(a/2)P_O(ψ²+Eχ²). From actual product stationarity, now Γ(z,f)=D_ψ z ∇f, D_ψ z=a P_O M_ψ P_E known, so
  **ℒ_m† zbar=−E[Lz|ψ]+div_{ρ_E}(Cov(z,b_E|ψ)+2a P_O M_ψ P_E).**
The actual generator identity from global normal form:
  (L+K_O+r)z=T_O−(a r/2)P_O φ²−(a u/6)P_O[φ Pφ³]+g²P_O[φ β]+a N e_0.
Thus all bare kinetic even-even/odd-odd quadratic active driving removed, but actual new **divergence diffusion flux** is explicit, including true marginal score. The constant Itô source at zero charge persists, distinct from independent external conjugate-field calibration. For nonzero e,d there is no direct constant source; the remaining thermal, mass, state-dependent noise, covariance flux and g² competitors are the real physical drift ledger. This is an exact mean-level form of the earlier endpoint/normalform compensation; z is not the measured odd detector mode.

## 3. Scope

This points to an actual elliptic mean/flux problem for hidden odd field controlling original even marginal curl and common movie residual. A uniform inverse on this problem needs true marginal spectrum and signed flux, not guaranteed by high-shell pointwise contraction. The original noisy cut has additional conditional means, and finite lag direction is not an instantaneous curl. No proof that m_d can be estimated by measured B m_e, or that their ratio scales with critical exponent. All physical sign, noise, projected cutoff, original φ retained. Gate D open, no new experiments, confirmation or Phase04.
