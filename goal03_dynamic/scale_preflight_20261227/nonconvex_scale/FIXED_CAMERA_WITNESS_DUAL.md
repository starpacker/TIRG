# Fixed-camera witness duality: use the physical passive resolvent rather than full-score fitting

Original fixed R3 passive Gibbs and original signed weak-drive response. Mathematical target only, not a newly certified camera coefficient. The preceding second potential residual is much smaller but its full-path upper is still too loose. A targeted lower-bound witness should avoid approximating the entire signed score.

For a fixed time-reversal-odd camera test φ(C), define u(x)=E_0[φ(C)|X0=x] under original passive law and actual detector. Its μ mean is zero by passive stationary reversibility. Let ψ solve −Lψ=u with centered mean. In WEAK_SCORE_MARTINGALE notation, S=ell0−ellT+DE/2 in any valid hidden-coordinate gauge. Since passive path plus camera is reversible, E[φ|XT=x]=−u(x). Therefore
    E[S φ] = (1/2) E[DE φ]+2 E[ell u]
           = (1/2) E[DE φ]+2 E[h a·∇ψ].
Use h and ell in the same coordinate gauge, e.g. h_c and tilde ell_c for nonzero-mode camera. The sign follows E[ell u]=−E[Lell ψ]=−E[a·∇h ψ]=E[h a·∇ψ] by divergence-free a. Thus the true second Poisson potential is unnecessary for a lower witness if one computes the **passive camera-conditioned scalar resolvent** well enough. For normalized φ,
    c_A ≥ |E[S φ]|²/(2 E φ²)
and likewise for B first score D; this is weak drive, not finite-g acceptance. No exact lower claim without a full error price.

An a posteriori dual certificate: take frozen passive ψbar, hbar (and approximate gauge derivatives), Jbar=hbar_c abar and improved centered second potential ellbar. Define rψ=u+Lψbar. Then
    ||∇(ψ−ψbar)||₂≤||rψ||₂/√λ
by passive spectral gap. If Jbar=∇ellbar+δμF+R_ellbar (exact skew decomposition), the difference between true E[h_c a·∇ψ] and
    E[ellbar u]+ E[R_ellbar·∇ψbar]
is bounded by
    ||R_ellbar||₂ ||rψ||₂/√λ
    + ||h_c a−Jbar||₂ (||∇ψbar||₂+||rψ||₂/√λ).
This splits the error as **product of two residuals** rather than multiplying a huge full-path norm by a generic score error. Derive by subtracting, skew term orthogonal to exact gradient, integrate ∇ellbar·∇ψ=ellbar u. All expectation under true passive law. The first h/gradient product error remains separately controlled by r1 L4 and projection error. The term E[ellbar u] is exactly passive movie expectation E[ellbar(X0) φ(C)], and approximation of DE may be bounded using camera-specific conditional nulls instead of generic full‐path variance. This is a substantive dual identity, not a proof that the expected residual product is small enough yet.

For the preexisting frozen degree-four time-odd A witness, its clean-camera conditional mean under reference OU consists of known Wick polynomials and coefficients already in FrozenMovie. Replace every factor (1−exp(−T sum q))^−1 used for discrete window control by 1/(sum q) for the continuous OU resolvent of the same conditional mean, keeping actual frame/detector geometry. This produces explicit fixed polynomial ψbar. If reference μ is Gaussian only for the auxiliary operator Lγ and Pγ, then
    rψ=u−uγ + C·∇ψbar,
    C=B0−Bγ.
The physical u−uγ can be bounded without using fitted trajectories: write each monomial conditional camera moment as interleaved multiplication and passive transition operators. Replace OU factors one at a time using exact Duhamel
    (P_t−Pγ_t)f=∫_0^t P_(t−s) [C·∇Pγ_s f] ds.
Choose unit powers in Hölder for the polynomial multiplication chain, contract P in each finite L^p(μ). All remaining OU polynomials and derivatives are known, and physical polynomial moment pricing is the only missing bound. No inaccessible active density or unpriced hidden score is needed. The asymmetric detector contribution is already encoded in fixed witness and independent noise. If this product-residual route remains too loose, keep negative rather than repeat large movie sampling.
