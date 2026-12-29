# Thin sharp Fourier shell: actual conditional mean-Hessian inverse trace reduces to fixed routed masks, with explicit high-transfer error

This continues true passive boundary conditional covariance comparison, which replaces covariance by inverse ACTUAL conditional mean Hessian M at O(R^-1) normalized trace error. It tackles the remaining deterministic (conditioned) positive multiplication compression in M, with no Gaussian/Wick replacement or change of physical outer cutoff. It is a method for evaluating centered boundary covariance contribution, not conditional mean covariance, true high score-dependent Q, active fixed-drive law or total J² source.

Let B_R be any symmetric fixed-width outer Fourier band (width w=O(1), possibly subset of such band) with cardinal O(R²), P_B its Fourier projection. Let f(s)=E_B ψ(s)^2≥0, actual conditional mean square field after conditioning all other modes, ψ=X/√R. Actual physical mean Hess M=a_B+αP_B M_fP_B, diagonal a_B=K_phys+r̃≥cI, α=ũ/2=1/6. All fields and coefficients may depend on the conditioned remaining field. True quartic stationary moments give E||f||_{L²(space)}²≤E∫ψ⁴=O(1), in the prior passive physical envelope (conditional Jensen). This is an actual source moment, not spatial supremum.

## 1. Thin-annulus overlap bound for arbitrary, even large, transfer momentum

For ℓ∈Z³, let N_B(ℓ)=#(B_R∩(B_R+ℓ)). There is a uniform constant C_w such that
    **N_B(ℓ) ≤ C_w R²/(1+|ℓ|).**
Proof: enclose disjoint fundamental unit cubes around every counted lattice point. Cubes lie in intersection of two spherical annuli of width bounded by original w plus √3/2, centers 0 and ℓ. For d=|ℓ|>0, take z along ℓ. Both squared radial distances ∈[(R−w')²,(R+w')²]. Their difference =2dz−d² confines z to an interval of length O(R w'/d). At every z, the annulus cross-sectional area is ≤π[(R+w')²−(R−w')²]=O(R w'), even near poles (clip negative inner disk). The intersection volume ≤C R² w'^2/d; combine single annulus O(R²) for small d. Cubes yield exact cardinal upper with same constant. This is all lattice transfers, not just fixed ℓ and not a fixed-shift union approximation at d∼R.

Consequently for arbitrary g∈L² with Fourier g_ℓ,
    ||P_B M_gP_B||_{HS}²=Σ_ℓ |g_ℓ|² N_B(ℓ)
        ≤ C R² Σ_ℓ |g_ℓ|²/(1+|ℓ|).
This is the thin-shell weighted operator price, even if g has substantial high Fourier content.

## 2. Preserve positivity when truncating actual conditional f

Use tensor-product Fejér filter on torus with Fourier coefficients
    χ_K(ℓ)=∏_{i=1}^3 (1−|ℓ_i|/(K+1))_+.
Its kernel nonnegative, integral1, finite support; f_K=χ_K*f≥0. This is an analytic approximation to evaluate M^-1, NOT a changed physical cutoff/field. True ||f_K||₂≤||f||₂ and ||f_K||∞≤C(K+1)^{3/2}||f||₂. Also
    |1−χ_K(ℓ)|≤ C min(1,|ℓ|/(K+1)).
The annulus overlap gives
    ||P_B M_{f−f_K}P_B||_{HS}² ≤ C R²/(K+1) ||f||₂²,
since sup_{d≥0} min(1,d/(K+1))²/(1+d)≤C/(K+1).

M_K=a_B+αP_B M_{f_K}P_B≥cI. Exact inverse difference and both positive inverse op norms yield
    ||M^-1−M_K^-1||_{HS} ≤ C R (K+1)^−1/2 ||f||₂.
For any matrix T on boundary band (can be signed or a fixed shift/mask, depend on conditioning) with uniformly bounded op norm:
    **R^-2 |Tr[T(M^-1−M_K^-1)]|
       ≤ C ||T||op (K+1)^−1/2 ||f||₂.**
Cauchy in probability for a low measurable weight Q gives actual E|Q times this trace| ≤ C (K+1)^−1/2 ||Q||₂, using true E∫ψ⁴ bound. The earlier actual conditional covariance trace error from replacing by R^-2M^-1 adds O(R^-1)||Q||₂. If K=R^ε slowly grows, this is a positive power reduction even without uniform spatial regularity of f. But attaching subsequent exact fixed-mask coefficients has separate uniformity issues; do not use finite-shift asymptotic blindly at growing K. For a small physical normalization such as E[X_qQ] extra relative moment bound still needed.

## 3. Finite routed-mask ledger for fixed K and approximation tolerance

Fix K, then choose finite L and restrict ||f||₂≤L; actual bad event has probability O(L^-2). Since inverse norm≤c^-1 and R^-2 rank(B)=O(1), the weighted trace neglected on this event is O(L^-1)||Q||₂, no unbounded polynomial on bad event needed (simply retain the exact inverse there as bounded remainder).
On good event M_K spectrum in [c,C_{K,L}], since f_K bounded. Constant boundary stiffness a_R=9+r̃ differs from a_B uniformly O(R^-1), giving O(R^-1) normalized trace error by exact resolvent. Choose large fixed D0≥C_{K,L}; convergent geometric resolvent expansion on good event:
    M_K^-1 = D0^-1 Σ_{n=0}^N (I−M_K/D0)^n + Rem,
    ||Rem||op≤c^-1(1−c/D0)^(N+1).
Hence the exact normalized trace can be approximated to arbitrary fixed absolute tolerance (weighted by ||Q||₂), *uniformly in R*, by first large K,L,N then R large. This is not a physical perturbation expansion and uses actual field coefficients f_K.

Each finite polynomial trace with a fixed Fourier shift/mask T is a finite sum over Fourier paths with all transfers bounded by K and depth N; coefficient is product of actual conditional f_K Fourier amplitudes, times exact number of retained initial indices with all routed constraints. For B fixed-width shell one must respect BOTH inner and outer bands; any additional original outer masks counted by joint-union cap theorem (tirg_actual_sharp_uv_joint_masks), not sum of independent caps. Trace of a nonclosing shift path is zero. Thus the surviving deterministic inverse boundary trace problem can be reduced to fixed-routed-mask incidence plus actual low-frequency conditional weight moments, with a rigorous tunable approximation error. No pseudo-differential or isotropic field assumption. A true limiting leading coefficient still requires actual weight limits (or signed envelopes), and a relative ξ^-δ target may need K,L,N growing with uniform incidence control. This does not prove the full covariance trace cancellation.

## 4. Scope
Only the centered conditional covariance part on the boundary strip has been reduced. Conditional mean covariance in total covariance identity, one-boundary/one-interior slots, active conditional law, score-dependent Q and high–low Schur reaction remain. It is an explicit way to use the multi-mask geometry in the actual ensemble rather than pricing all high convolution transfers by one absolute norm. Need next identify physical coefficient signs/weights and combine with nonlocal |k| candidate, not discard it. No physical acquisition, no confirmation. Gate D remains open.
