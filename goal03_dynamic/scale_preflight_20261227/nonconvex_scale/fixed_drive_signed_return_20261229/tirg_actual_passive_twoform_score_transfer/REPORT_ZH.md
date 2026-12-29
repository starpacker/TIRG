# Actual passive weak score transfer: a linear two-form dual reduces squared error to true degree-four moments

Original real finite-dimensional passive μ∝e^-U (actual quartic, not Gaussian), physical pure J or any quadratic source V. Compare with independently fixed Gaussian γ of the same cutoff and harmonic rates ω_k=K_k+m>0 (m=2.5 in the earlier R3 actual Ritz comparator, not a physical parameter change). This supplies a potentially much tighter source-specific estimate than the global density-factor bound on ||j_γ||, using newly certified actual static Gram intervals.

Let s and s_γ be the exact corresponding first stationary score Poisson solutions, j_μ=V−∇s and j_γ=V−∇s_γ. True weighted solenoidal projections in their own laws. Work in real orthonormal coordinates, differential forms convention inner product on two-forms Σ_{i<j}M_ij N_ij. For antisymmetric two-form M, actual weighted codifferential
  (δ_μ M)_i=Σ_j(∂_j M_ij−U_j M_ij).
Then div_μ(δ_μ M)=0 identically by skew derivatives of μM. Integration by parts gives
  **〈F,δ_μ M〉_μ=〈dF,M〉_μ**, (dF)_ij=∂_i F_j−∂_j F_i.
All polynomial forms below actual finite-R domains by confining moments and cutoff.

## 1. Exact Gaussian linear two-form and true solenoidal dual

Let A2^γ=−L_γ+Hess U_γ acting on two-form index pairs (Witten Laplacian). Define
  **M=(A2^γ)^−1 dV.**
For quadratic V, dV linear. In real Fourier eigenbasis each coefficient of X_k in M_ij is exactly that of dV_ij divided by ω_i+ω_j+ω_k. This holds irrespective of degeneracy; all positive. Since d²V=0 and the denominator symmetric in i,j,k, dM=0, or equivalently d commutes with A2 and A3 invertible. In Gaussian law,
  d δ_γ M=A2^γ M−δ_γ dM=dV,
  div_γ δ_γ M=0.
The difference V−δ_γ M has zero ordinary curl on Euclidean field space, hence is a gradient, and the score Poisson equation with constant normalization identifies
  **δ_γ M=j_γ.**
This independently constructs Gaussian weak current without arbitrary choice of gradient potential.

Now keep the *same mathematical M* but form W_μ=δ_μ M. This is exactly solenoidal under the true quartic μ, even though M came from comparator. Since V−∇s_γ=j_γ, actual projection gives
  ∇(s−s_γ)=Π_grad^μ j_γ=Π_grad^μ(j_γ−W_μ).
Consequently
  **||∇(s−s_γ)||_μ² ≤ ||j_γ−W_μ||²_μ
       = ||j_γ||²_μ + ||W_μ||²_μ −2〈dV,M〉_μ.**
No Gaussian-to-actual current equality assumed. This is an actual primal-dual cancellation; individual terms may be large and must be combined with exact signs. Alternative direct residual j_γ−W_μ is contraction of linear M with true gradient mismatch (∇U−∇Uγ), nominal degree4 vector; direct norm would need degree8 moments. The exact form identity below avoids that.

## 2. Actual Witten Weitzenböck identity lowers the physical moment degree

On true weighted two-forms, exact integration by parts / Witten Laplacian:
  ||δ_μ M||²+||dM||²= Eμ [Σ_k||∂_k M||²+〈M,(Hess U)^[2] M〉].
The index action is Hess U on each of the two slots:
  (H^[2] M)_ij=Σ_k[H_ik M_kj+H_jk M_ik].
Thus because M linear and dM=0,
  **||W_μ||²=constant derivative norm + Eμ〈M,(K+r)^[2]M〉
                             +(u/2)Eμ〈M,(P M_{φ²} P)^[2]M〉.**
The first term exact rational; second actual true quadratic powers; third actual quartic moments with exact cutoff. It follows that the entire score-gradient transfer bound is evaluated using only **true static degree≤4** moments: j_γ quadratic, dV·M quadratic, Witten potential term quartic. Suitable static intervals are the refined actual R3 Schur powers and the charge-specific fourth IBP ledger, including exact Gram signs. It is critical to align sign/metric coefficients and combine common monomials before intervals, otherwise cancellation is lost. A true interval computation may still be too broad; this theorem alone is not a numerical score cap.

## 3. Variational strengthening with actual static two-form Gram

For any polynomial antisymmetric M' (not necessarily chosen from comparator), δ_μ M' true solenoidal. Exact dual functional
  2〈dV,M'〉_μ−||δ_μ M'||² ≤||j_μ||².
Combining with any gradient score trial s0,
  ||∇(s−s0)||² ≤||V−∇s0||² −[2〈dV,M'〉−||δ_μ M'||²].
If M' is linear closed, all required moments are still degree≤4. Thus one may optimize a finite actual two-form basis using verified static intervals, without computing full hidden fifth-degree Poisson graph or changing the active physical source. Mγ is the natural first trial, for which comparator error cancels exactly as above. This specifically targets the previous coarse gradient-transfer cap164.75 in actual fixed-gap weak source matrices. No numerical bound claimed until true evaluation and interval arithmetic completed; no physical acquisition, confirmation, or Gate D pass.
