# B06/B10 — sharp joint high-block contraction criterion: one deterministic multiplier constant
2026-12-30. Original physical stationary M1 zero field, fixed a=.18√3. This is an exact deterministic optimization of the original full drift Jacobian, not a Gaussian or posterior approximation. It gives a direct route to the **simultaneous** high block required after the individual-shell proof. This route has not been closed.

## 1. Exact elimination of arbitrary background field
Normalize real v in any Fourier tangent subspace E (e.g. union of all nonzero modes |k|/R≥1/4). Set M_v=Π_original M_{v²} Π_original on the entire original real sphere, ℓ_v=Π_original D_sp²(v²). Actual background ψ remains any real retained field, not high-band-restricted. For a fixed nonzero trigonometric polynomial v, M_v is positive definite in finite dimension: v is nonzero a.e. and ∫v²ψ²>0 for each nonzero ψ. The actual symmetric Jacobian form is
 ⟨v,b'(ψ)v⟩=−9||D_sp v||²−τ||v||²−ψᵀM_vψ/6−a ℓ_vᵀψ.
This follows by integrating the active term 2a∫vDψ·Dv=−a∫ψD²(v²). The original projection drops only in the pairing with v, not in the optimized background.

Complete the real quadratic exactly at ψ_*=−3a M_v⁻¹ ℓ_v:
 **sup_ψ ⟨v,b'(ψ)v⟩ = −9||D_sp v||²−τ||v||²+(3a²/2)ℓ_vᵀM_v⁻¹ℓ_v.**
A background constructed from this formula is an allowed deterministic Galerkin configuration, though not necessarily typical under true stationary dynamics. Therefore testing joint contraction is exactly equivalent to bounding the generalized inverse multiplier of v, not to summing individual shell inequalities. If an actual Fourier v violates the RHS negativity, its ψ_* provides a rigorous deterministic counterexample. No need to optimize two unrelated fields concurrently.

Equivalently ||M_v^-1/2 ℓ_v|| equals sup over ψ of |∫ψ D²(v²)|/||ψ v||, preserving all original modes in ψ. For v supported near a single eigenshell the earlier B10 certificate bounds this. For a broadband union, M_v contains cross-shell interference and cannot be replaced by a block diagonal matrix.

## 2. Explicit threshold for union of κ≥1/4
A sufficient full-band inequality would be
 **|∫ψ D_sp²(v²)| ≤ c ||ψv||₂ ||D_sp v||₂**,
 for all original retained backgrounds and all v in E. This is a different normalization from the existing near-eigenshell I bound, for which I=(1/2)∫ψD²(v²). Young or the exact optimizer then yields
 sup_ψ⟨v,b'(ψ)v⟩ ≤−[9−(3a²/2)c²] ||D v||²−τ||v||² .
With a²=.0972, τ≥−.234, κ≥.25:
- if c≤6, the coefficient 9−.1458×36=3.7512, giving uniform contraction margin 3.7512/16−.234=.00045>0;
- if c≤5.9, margin >.01129 (exact .011293875).
Equivalently since original I uses half of ∫ψΔ(v²), it suffices to bound its ratio |I|/(||ψv|| ||Dv||) by 3 (or 2.95 for margin). The existing individual-shell proof does **not** establish that number across the union. This gives a sharply stated sufficient multiplier target, with no unquantified physical scale or density assumption.

## 3. Diagnostic search and a proof caution
A finite 1D cosine-only exploratory search was performed in JS at R=8,12,16,24, κ≥1/4, optimizing the exact background quadratic by numerical Cholesky for each trial v. Best found local values of the maximized Jacobian form (τ=−.234, ||v||=1) were about −.3103,−.3103,−.3103,−.4346. This is NOT an interval certificate or an exhaustive search; it neither proves stability nor excludes genuinely 3D mixed-frequency violations. The output vectors are recorded only as diagnostic data. Do not spend more time on blind random trials; the next rigorous step must bound the exact weighted inverse multiplier or produce a concrete rational counterexample.
For numerical auditing of the exact formula, the Fourier matrix M_v entries are finite polynomial convolutions and ℓ_v carries explicit squared lattice rates. A verified trial uses interval Cholesky or exact rational real sine/cos coefficient normalization and Schur complement (test ψ directly if solving is inconvenient). For a proof uniform over v, one needs an analytic weighted Bernstein/zero-set inequality controlling the inverse multiplication form. It is not sufficient to cite ordinary Bernstein ||D(ψv)||≤2||ψv||: this does not separately control the two product derivatives. Neither local shell contraction nor broad-band random tests imply joint contraction. Also even a successful high-union contraction would leave the actual low-frequency group plus cross-block feedback, and the signed C_H/current source bound must be paid. No new physical acquisitions or Gate D PASS.
