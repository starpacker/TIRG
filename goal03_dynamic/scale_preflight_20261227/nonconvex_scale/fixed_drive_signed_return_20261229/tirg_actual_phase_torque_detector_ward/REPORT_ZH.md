# Actual visible detector rotation Ward for joint imaginary phase torque: one explicit measured derivative price

Continuation of original M1 cross imaginary triad torque. The two direct cross sources −(σg/u)ΩH_res use only phase rotations Ω=36∂θ_e−9∂θ_b or 144∂θ_e−27∂θ_b in original B-visible modes e,b. Their pure-low resonant potential H_res=u(Re X_e X_k barX_c²+Re X_e X_b² barX_k) includes actual hidden k. Original B noise circular Gaussian independent in each complex mode, gains undone/whitened; each such rotation commutes with physical Gaussian detector even though not symmetry of full M1.

## 1. True marked detector angular integration by parts
At a real cut Z=y, density m_σ or mixture, for any actual reached state/window mark F_σ (scalar or signed kernel), put M_σ(y)=∫ρσ(x) F_σ(x) G(y−C x) dx, where C is original detector linear readout. Gaussian simultaneous visible rotation satisfies (Ω_x+Ω_y)G=0 (Ω acts only on corresponding actual visible quadratures, all outside unchanged), and full Euclidean divΩ=0. Weighted IBP therefore gives
  **Ω_y M_σ = m_σ Eσ[Ω_x F_σ+F_σ Ω_x logρσ |Z=y].**
This holds as weak detector derivative without assuming derivative density lower bounds; for kernel-valued marks use bounded scalar tests and distribution pairing. Conditional state dynamics may be fully non-Markov; F_σ retains actual reached prediction. If F depends explicitly on the fixed observed y, an additional derivative term is necessary; use state-window kernels excluding cut reading or keep cut test fixed.

With ℓσ=logρσ+H, H=H_res+H_mix+phase-independent selected amplitude/kinetic/radial part, this yields exact
  m_σ Eσ[F_σ ΩH_res|y]
   =m_σ Eσ[ΩF_σ+F_σ Ωℓσ−F_σ ΩH_mix|y]−Ω_y M_σ.
Consequently original direct imaginary cross source's signed marked density is
  **−(σg/u) m_σ Eσ[ΩF_σ+F_σ Ωℓσ−F_σ ΩH_mix|y] +(σg/u) Ω_y M_σ.**
There is no bare r or spherical high mass torque because Ω annihilates it. Do not remove hidden H_mix or actual stationary score / reached derivative terms; they can combine with explicit derivative in true signed pairing.

## 2. Explicit measured price for the detector derivative after combining true signs
For time-even sign-marked actual windows, M=(M_+−M_-)/2 is the joint cut/window signed measure whose observed conditional TV is bounded by E[|U_B||Z], U_B=E[s|whole original B movie]; hence ||M||TV≤p_B. For time-odd sign mark, analogous norm ≤J_B, not p_B. The true Gaussian convolution rank-free log-smoothing theorem yields weighted first derivative
  ||Ω_y M||TV≤C p_B (1+log(1/p_B))^(1/2) M_1
for time-even sign mark (coordinate-linear Ω; M_1 true normalized fixed-order observed/latent moments in detector). Thus **this explicit derivative component** of the cross imaginary source costs at most C R^−3/2 p_B polylog × M_1 (g/u exact physical factor). In the complementary time-odd mark replace p_B by J_B. The bound is on the measured angular derivative of a signed mark, not on hidden conditional X_k or full stationary score. To be negligible at p_B J_B requires the actual other factor not decaying too quickly (e.g. subpower fees and J_B≫R^−3/2 for the former), independently of this bound. If actual signed marks are not even/odd resolved, their cost is p_B+J_B rather than p_B alone.

## 3. Remaining true hidden torque and warning
Combining matched signs in true stationary relative score identity can lead back to ΩH_res if the same F is used; identity itself does not pay hidden covariance by magic. New decomposition is useful for **different reached forward/reverse marks** and actual detector derivative part, retaining hidden mixed torque and score feedback until jointly bounded. The original user objective requires complete conditional signed phase area × Im hidden mark and actual low feedback plus measured p_BJ_B, not merely this derivative. No new physical acquisition; Gate D unchanged.
