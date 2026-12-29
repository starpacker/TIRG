# 原 M1 固定驱动隐藏和腿：标记读出导数与真实条件低反馈

Source-only mathematics. Read recovered collaboration proof `recovery_archives/collab_signed/TIRG_Phase03_signed/{kernel.md,curl/movie.md,curl/transfer.md}`. Original B e=c−b,b,c and h=.004, η hidden sum coordinate q=b+c=(2,3,0) retained R≥4. Physical sign arm σ∈{±1}, playback ε∈{±1}, drift b_σ=b0+σ gβ with β=9P|∇φ|² (reverse sign if physical convention opposite), current v_σ=b_σ−∇logρ_σ. All real coordinates or complex linear combinations with real orthonormal factors. D=1. No change to original detector or model.

## 1. Exact hidden marked detector derivative

Apply precisely the smooth physical-time tent variation from curl/movie.md to b,c real coordinates. For hidden curl block A⁺ with entries linear in X_q, let W⁺_{jk}=σ Σ_i A⁺_{ji}(X_τ) I_i, where I_i is the same adapted stochastic tangent integral; q distinct from b,c so D_i A⁺=0. Conditional first-order variation at exposures occurs only for selected b,c frame k. For Y the common two-leg five-frame detector and ℓ=1,ε,
 E[ℓ W⁺_{jk} f(Y)]=Σ_i σ_noise,i^{-1} E[ℓ σ A⁺_{ji}(X_τ) ∂_{ki} f(Y)].
Consequently E[ℓ W⁺_{jk}|Y=y]=−Σ_i ∂_{ki}(m E[ℓ σ A⁺_{ji}|Y=y])/(σ_noise,i m). This identity uses the hidden actual mark, not an invented detector noise substitution. The Gaussian derivative theorem in curl/movie.md applies to each term with d=||E[ℓ σ X_q|Y]||₂ and b=||X_q||₄. In particular if d were bounded by the appropriate p or J, its derivative would inherit that bound up to logarithms and actual g(K_c−K_b)/noise scale. This is an exact same-camera marked formula, not yet its required relative estimate.

Write Y^B for full original B readings. Exact conditional tower splits
 E[ℓ σ X_q|Y] = E[E[ℓ σ|Y^B] E[X_q|Y^B] + Cov(ℓ σ,X_q|Y^B)|Y].
First term priced by same interpolation as visible leg, assuming needed actual normalized moments. Second is actual hidden mark covariance; it is not zero by charge or sign parity. q is fixed low momentum, hence the high-shell estimate cannot supply it.

## 2. Actual posterior Ward for the hidden mark

Fix labels (σ,ε), and condition on the entire original movie Y^B=y (or only Y). Work in playback time t with true generator L^{σ,ε} and drift b^{σ,ε}=b_σ−(1−ε)v_σ, stationary law ρ_σ; its adjoint drift switches ε. At an exposure t, conditional state density proportional to ρ_σ F_-(x) G_t(x) F_+(x), where F_- is the true past-message likelihood using adjoint semigroup, F_+ future-message likelihood using forward semigroup, and G_t detector likelihood for that exposure. For t between frames G_t=1, messages have corresponding continuous propagation. Positivity and smoothing imply these messages strictly positive at finite R. Hidden q is not measured at any exposure: ∂_q G_t=0.

Conditional spatial IBP with constant hidden direction yields
 0=E[∂_q logρ_σ+∂_q log F_-+∂_q log F_+ |Y^B,σ,ε].
Write a_q=K_q+r. Since ∂_q logρ_σ=b_{σ,q}−v_{σ,q}, multiply by ℓσ and average over labels to obtain the exact true hidden mark relation

 a_q E[ℓσ X_q|Y^B] = E[−(u/6)ℓσ C_q + ℓ g β_q −ℓσ v_{σ,q} + ℓσ (∂_q log F_-+∂_q log F_+) |Y^B].   (A)

For q=b+c, β_q includes exactly −18(b·c) X_b X_c=−54 X_b X_c, so the explicit joint low response is −54g E[ℓ X_b X_c|Y^B], with all other legs, quartic feedback, actual current and true past/future propagation still inside same conditional pairing. Formula valid for complex coordinate by linearity. This is neither passive conditional Gibbs nor a statement about clamped high law. For t between exposures, same identity applies without G. No division by a_q is necessary, which is important because renormalized bare r_R may make a_q small or negative even though q retained. If integrability of log-message derivatives is at issue, multiply by posterior normalizing factor and use ordinary weak derivative of ρ_σ F_- G F_+, finite R cutoffs; no assertion of uniform log-gradient norms.

## 3. Exact finite-h marked propagation with both low feedbacks

For fixed y and labels, conditional bridge on each open interframe physical playback interval has forward drift b^{σ,ε}+2∇log F_+ and reverse drift b^{σ,−ε}+2∇log F_-. This follows directly from the actual Markov semigroups and Doob transform of each detector likelihood; no assumption of power Markov closure or same forward/reverse filters. Thus writing M_q(t)=E[ℓσ X_q(t)|Y^B], differentiation of the hidden coordinate (away from exposure endpoints) gives the exact forward equation

 M'_q = −a_q M_q + E[−(u/6)ℓσ C_q +ℓ g β_q −(1−ε)ℓσ v_{σ,q}+2ℓσ ∂_q log F_+ |Y^B].   (B)

The reverse equation for derivative in *increasing playback time* is the negative of reverse drift expectation, with F_- in place of F_+. Average the two equations and use (A):

 M'_q = E[ℓσ (ε v_{σ,q}+∂_q log F_+−∂_q log F_-) |Y^B].   (C)

This is exact common-gradient cancellation in true full conditional low-mode propagation (linear kinetic, mass and quartic gradient terms canceled jointly, not individually declared small). The symmetric message sum in (A) and antisymmetric difference in (C) are different quantities. Conditional state law is continuous across observed exposure times since latent paths continuous and all movie observations already conditioned, so integrate across each original interval:

 M_q(t+h)−M_q(t)=∫_t^{t+h} E[ℓσ (ε v_{σ,q}+∂_q log F_+−∂_q log F_-) |Y^B] dr.

This integral retains the actual original finite h=.004, all stationary endpoint and low feedback. Equivalently (B) has exact scalar variation-of-constants with e^{-a_q h} and the full signed joint forcing (including explicit −54g X_b X_c). If q has no uniform positive a_q, that expression does not yield uniform damping. Lens of (C) may be more useful because it needs no bare gap or derivative of calibration. Neither identity pays initial hidden mark nor establishes smallness of the conditional message difference, current or their signed sum. Pairing with actual reached power innovation allows Fubini/weighted conditional integration under genuine joint integrability; do not use physical time t as Gaussian revelation parameter.

## Scope

These equations expose the exact conditional covariance remaining in marked detector price, with the explicitly physical b+c←b,c low excitation and conditional adjoint feedback. For radial antisymmetric power tests the curl contraction is Re(X_q conjugate(X_b X_c)) times the antisymmetric product of radial gradients; reached predictions may contain tangential contributions, as in ACTUAL_SUM_LEG_SIGNED_WARD_ZH.md. The weighted Q path formula I=E α k (QO) L M from kernel.md removes stationary differences, not the posterior current/message terms above. No proof that their projection is O(Jp) in the critical family; no actual population bound invented from static calibration. No new physical sampling or Gate D claim.
