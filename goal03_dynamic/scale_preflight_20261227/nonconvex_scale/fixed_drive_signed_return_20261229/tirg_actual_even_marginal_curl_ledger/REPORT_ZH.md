# Actual original parity-even marginal current: passive conditional force curl cancels exactly; quadratic sign-even competitor ledger

Original stationary fixed-sign M1, ψ=P_Eφ all even-parity physical modes (odd k_x), χ=P_Oφ all odd-parity modes. Compare original E readout sector, not the artificial horizontal section of transformed coordinates Y. Full law ρσ(ψ,χ), stationary density positive smooth at each fixed finite R. U potential, ℓ=logρσ+U (constant immaterial), a=σg. Actual even drift
  b_E(ψ,χ)=−∇_E U + a B_E, B_E=2P_E∇χ·∇ψ.
The true marginal current is j_E(ψ)=ρ_E(ψ)̄v_E(ψ),
  ̄v_E=E[b_E|ψ]−∇_ψ logρ_E.
No claim marginal ψ dynamics is Markov; this is its exact instantaneous stationary flux and weak antisymmetric form. Only original ψ appears; no hidden endpoint replacement.

## 1. Exact original-sector conditional curl

For any smooth integrable F(ψ,χ), differentiate true conditional law:
  ∂_i E[F|ψ]=E[∂_i F|ψ]+Cov(F,−U_i+ℓ_i|ψ).
Hence (orientation curl_ij=∂_i ̄v_j−∂_j ̄v_i)
  **curl_ij = a E[∂_i B_{E,j}−∂_j B_{E,i}|ψ]
          +a[Cov(B_{E,i},U_j)−Cov(B_{E,j},U_i)|ψ]
          +Cov(b_{E,j},ℓ_i|ψ)−Cov(b_{E,i},ℓ_j|ψ).**
Both the direct passive Hessian and the passive force–force covariance cancel exactly by symmetry, for the *actual active conditional law*, not just Gibbs. The first active curl is 2a(K_i−K_j)E[∫χ e_i e_j|ψ] with orientation chosen e_j index row; verify using B_E=(Mχ K−K Mχ+M_{Kχ})ψ, ∂_i B_j−∂_j B_i=2(K_i−K_j)(Mχ)_{ji}. The score covariance terms contain true non-equilibrium response and must not be omitted. Under R, ψ fixed and χ→−χ exchanges σ; pure conditional curl is consequently even in physical sign, as it must for original A/common. This does not turn ℓ into passive score.

## 2. Exact leading Taylor algebra for original E marginal, not transformed horizontal slice

At fixed finite R, ψ→−ψ is a real translation by half x period, preserving each sign-arm dynamics and law (χ unchanged). Thus conditional χ law even in ψ; ∂_i logρσ(0,χ)=0. Decompose at arbitrary ψ
  b_E(ψ,χ)=D(χ)ψ−(u/6)P_E ψ³,
  D=B+a S+a C, B=−(K+r)−(u/2)P_E M_{χ²}P_E,
  S=P_E M_{Kχ}P_E, C=[P_E Mχ P_E,K].
B,S selfadjoint, C skew. Set Dbar(ψ)=E[D|ψ]. At ψ=0, true conditional χ law translation-invariant, E C(χ)|0=0 (nonzero charge mean zero, zero-charge commutator zero), and Dbar(0) symmetric. Hence original E projected current curl at ψ=0 is exactly zero; its first ψ derivative zero by translation parity. This differs from holding transformed y_O fixed, which tilts the original physical tangent.

At second order use actual log-score Hessian, writing ℓ_{kl}(χ)=∂_{kl}ℓ(0,χ):
  T_{ji,kl}=∂_{kl} Dbar_{ji}(0)
            =Cov_{χ|0}(D_{ji}, B_{kl}+ℓ_{kl}).
The conditional normalizer contributes only a constant removed by covariance, and first scores vanish exactly. This requires finite-R differentiation under actual conditional integrals (can first use compact χ localization, then appropriate fixed-R score integrability; if not established for a given score Hessian keep the distributional identity). The marginal drift cubic piece is ½Σ_{ikl} ψ_i ψ_k ψ_l T_{ji,kl} minus the original cubic gradient. Its quadratic curl is
  **½Σ_{kl}ψ_kψ_l(T_{ji,kl}−T_{ij,kl})
      +Σ_{kl}ψ_kψ_l(T_{jk,il}−T_{ik,jl}).**
The bare passive covariance T^0_{ji,kl}=Cov(B_{ji},B_{kl}) is symmetric within pairs and under pair swap. The corresponding cubic vector is the gradient of (1/8) Σ ψ_jψ_iψ_kψ_l Cov(B_{ji},B_{kl}); hence it contributes exactly zero to this quadratic curl, even evaluated under actual active χ|0. The remaining coefficient is explicitly
  **T−T^0 = a Cov(S+C,B)+Cov(B+a S+a C,ℓ_Hess).**
It contains odd conditional χ correlation times a, and full actual log-score response. Neither term follows from bare transformed g² curl alone. In particular the actual transformed-coordinate horizontal metric curl can be nonzero at ψ small without establishing original ψ marginal curl, since the true camera tangent and conditional average are different. The above is exact original-coordinate competitor target without replacing state-dependent noise or score.

No assertion that the finite-R local Taylor coefficient is nonzero, critical-uniform, or controls fixed h. The full marginal flow also has memory/conditional return and detector smoothing. This report narrows the physical instantaneous source to true active conditional means, conditional thermal/active correlations and actual score, and proves the pure passive covariance cancellation. No new samples, confirmation, Phase04; Gate D remains open.
