# Exact active-derivative conditional remainder reduction
Original physical zero-external-field finite-cutoff model. This is an error representation, not an evaluated active residual bound.

Let the passive generator L=Lγ+C∇, and first derivative of the translated active generator B=b_c·∇, holding the initial state fixed. On each observation gap let P0, PC, PB, PCB be the auxiliary OU conditional polynomial with respectively no insertion, one C, one B, or both C and B in both possible orders. Multiply by each stored observed coordinate at observation jumps, retaining all earlier slots and the originally defined Wick subtraction. The first-order trial at active parameter g is P0+PC+g(PB+PCB). The exact backward generator residual at zeroth order is R0=C∇PC times the past raw-observation factors. Its derivative is R1=C∇PCB times the same factors. This follows by cancellation of the defining inhomogeneous OU evolution equations; in particular the term B∇PC cancels against the PB/PCB trial equation, not a missing derivative.

With exact terminal condition, Dynkin's formula identifies the true conditional error as E_g integral of the generator residual on the true path, given X0. Differentiating at g=0 (B is the first-order drift in the same translated gauge) gives
    u_B−u_B^γ−u_CB^γ = E_mu[ ∫_0^T (R1(t) + R0(t) J_t) dt | X0 ],
    J_t = (1/√2)∫_0^t b_c(X_s)·dW_s^mu.
Terms from a g² drift correction do not occur in this first derivative. The passive initial distribution is fixed here: its active density derivative is separately handled by the Hodge/stationary terms. For the finite-dimensional Fourier cutoff, b_c is degree two and |b_c|² ≤ C(1+||X||⁴). The passive confining quartic potential gives E_mu exp(η|b_c|²)<∞ for some η>0, hence by time Jensen the path exponential is finite for sufficiently small g, giving local Girsanov differentiation and integrability of the polynomial residuals.

On the auxiliary stationary Gaussian path with reference mass m=1.5, write the same canonical Itô integral as
    J_t = (1/√2)∫_0^t b_c(X_s)·dW_s^γ
          + (1/2)∫_0^t b_c(X_s)·[Bγ(X_s)−B_passive(X_s)] ds.
This change is an identity of stochastic integrals along the same canonical path, not a change of the physical model. Under the Gaussian reference, the first term lies in chaos degrees ≤3 (adapted quadratic integrand), second term in degrees ≤5 (linear/cubic physical drift difference). R0 degree ≤8 and R1 degree ≤9; the signed product R0 J_t has finite chaos degree ≤13. The earlier direct Gaussian path transfer applies also to these L² limits of fixed-degree polynomial path functionals.

Consequently Minkowski and conditional Jensen give the strict route
   ||u_B−u_B^γ−u_CB^γ||_mu ≤ ∫ [T9(t)||R1||_γ + T13(t)||R0 J_t||_γ] dt.
Alternatively transfer the signed R1+R0J together using T13, potentially preserving cancellation. Each physical path prefix can be extended to the rational interval upper endpoint; no independent-increment approximation, no new active movie required. This closes the conceptual derivative-of-conditional-error gap. Actual signed R1 and score-product Gaussian covariance/integration still must be priced. Do not multiply the already-small R0 L² bound by an unbounded b_c without a valid weighted estimate; do not replace the score by its unconditioned RMS without accounting for correlations. Stationary ψ correction and finite-drive/scale gates remain separate.
