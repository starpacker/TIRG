# Vectorized hidden-mode conditional null: no 123-dimensional derivative loop

Same original passive stationary physical law and weak-drive trial Sbar, no camera coefficient or source change. Extends HIDDEN_TRANSLATION_CONDITIONAL_NULL.md beyond the uniform coordinate, for an arbitrary orthogonal fixed projector H into the kernel of the entire frozen camera (for A, six observed real coordinates excluded).

Choose orthonormal real hidden directions e_i, constant in time. Under deterministic translation of passive path along e_i, the exact tangent likelihood
    U_i=1/2 e_i·[B0(X0)+B0(XT)−∫LB0(X_t)dt].
As before, for any smooth F_i, E[∂_i F_i+F_i U_i|C]=0. Let v=H(X0+XT)/2 and choose F_i=Dbar v_i. Summing over all hidden directions produces the explicit scalar null
    Z_H = v·[∇hbar(X0)−∇hbar(XT)+∫ Db(X_t)^*∘dX_t]
        + Dbar[rank(H)+v·U],
    U=1/2[B0(X0)+B0(XT)−∫LB0(X_t)dt].
The derivatives ∂_i v_i=1 in projected real coordinates. v is time-even and Dbar time-odd, so the null is time-odd. More generally use independent shell projectors H_j, including only non-camera modes, and multiply by even polynomials with explicit directional derivative. This allows many hidden mode directions to be controlled at a cost linear in trajectory length rather than number of directions. No approximation error in null due to choice of hbar; discretization still must be priced.

Two exact Fourier/local identities make evaluation inexpensive. In original real Fourier coordinates let F be physical field, K=−Δ_space (diagonal on retained modes), projection Π; b=Π(F KF)−KΠ(F²)/2. Then for any retained vector w:
    Db(X)^* w = Π[(KF) w]+ KΠ[F w]−Π[F (K w)],
    LB0 = −(I+K)B0−Π[F² B0]/2−N X.
First follows differentiate b and move K by self-adjointness, second uses DB0 and Δ_X ΠF³=6N X by completeness sum_i e_i(r)²=N. No dense tensor or finite-difference path derivative. Midpoint/trapezoid approximations to the Stratonovich integral require common refinement, not exact arithmetic by themselves. Test independent finite-difference derivatives on actual physical R3 Gibbs fields, reported separately; this is algebra validation only.

This is not merely a uniform translation of the physical active field; the gauge here is a passive-path integration-by-parts control that leaves the noisy observations unchanged. It is valid even though b depends on nonzero hidden modes, because the full Db term is retained. In an A/B comparison each camera must use its own kernel and unchanged physical process.
