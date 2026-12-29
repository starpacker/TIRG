# Fixed-drive hidden-sum normal form: exact visible correction is controlled by the common arrow itself

Original actual M1 with same five-frame Gaussian camera, two common nonzero modes b,c, hidden k=b+c. Physical fixed drive s_label g and exact active quadratic vertex. Previous root paired normal form U_k=X_k+s_label g X_b X_c (plus actual full residual) and collaborator hidden mark detector identity. This report pays **only the explicitly visible quadratic correction** to that hidden mark, with original readout and no new samples. It does not identify the full three-way conditional moment with products of marked means.

## 1. Actual hidden mark correction as a marked Gaussian polynomial operator

Use real whitened observed coordinates Y_j=X_j/σ_j+N_j (with physical gain folded into σ), labels ℓ=1 or ε, P_ℓ(y)=m(y) E[ℓ|Y=y]. The underlying noise-free X and labels independent of original detector Gaussian noise. For any distinct whitened real coordinates i,j (b,c real components, possibly different frames),
 **m E[ℓ X_i X_j|Y]=σ_iσ_j (y_i+∂_i)(y_j+∂_j)P_ℓ.**
Exact Gaussian convolution, no assumption actual state Gaussian. Complex X_b X_c is a finite linear combination with signs of such real products. At same exposure, exact normal form
 s_label X_k = s_label U_k − g X_b X_c
gives hidden detector mark correction:
 m E[ℓ s_label X_k|Y] = m E[ℓ s_label U_k|Y] − g σ_bσ_c Σ_{i,j} c_{ij}(y_i+∂_i)(y_j+∂_j)P_ℓ.
Here c fixed complex/real normalization, and no assumption U_k has any small posterior.

Actual marked curl score tent formula in collaborator report gives E[ℓ W^+|Y]=−Σ σ_receiver^-1 ∂(m E[ℓ s_label A^+_{ji}|Y])/m, with A^+ linear in X_k coefficient a=g(K_c−K_b). Substitution shows **correction score** is a finite linear combination of derivative of above polynomial operator with coefficient a g σ_bσ_c/σ_receiver. Retain units; no assumption a scalar R power without physical detector calibration.

## 2. Exact signed observable pairing avoids pricing independent likelihood derivatives

For any actual smooth polynomial test O(Y) of original common movie, integration by parts in whitened readout gives
 **E[ℓ X_i X_j O(Y)] =σ_iσ_j E[E[ℓ|Y] (Y_i−∂_i)(Y_j−∂_j)O(Y)].**
For correction score C^corr_ℓ from an extra curl derivative on marked density,
 **〈O,C^corr_ℓ〉 = Σ c_{ijk}(a g σ_iσ_j/σ_k)
  E[E[ℓ|Y](Y_i−∂_i)(Y_j−∂_j)∂_k O(Y)]**
with actual sign from the definition (minus mark correction and minus derivative may give net plus/minus; termwise physical signs retained). This identity transfers all three derivatives to the known readout polynomial and retains actual sign. No need logarithmic analytic continuation or absolute norm of a hidden state for this pairing. With actual original bounded-degree polynomial O and its true fixed-order readout moments, Cauchy prices it by
 |〈O,C^corr_ε〉|≤ Σ |c a g σ_iσ_j/σ_k| ||(Y_i−∂_i)(Y_j−∂_j)∂_k O||₂ · d_ε,
 d_ε=||E[ε|Y]||₂ (common observation arrow).
For ℓ=1 factor d_1=1. Hence **odd visible correction is proportional to the actual common observed arrow**, not an independent hidden competitor with no arrow factor. This is a real signed-pairing upper budget using original observation only.

If all involved O norms and detector scale factor σ_iσ_j/σ_k make coefficient small (e.g. g² times matched subpower engineering amplitudes), then when deriving an inequality of the form d_ε≤A+δ_R d_ε for a total observed response, these *explicit correction terms* can be absorbed 1/(1−δ_R). This is conditional algebra, not assertion that δ_R small under unproved critical moment/scaling or that all such terms appear with that form in the full K_t. For normalized finite polynomial subspace, derivative norm must be priced jointly (Gram may become ill-conditioned), not inferred from polynomial degree alone.

For full correction score L² rather than polynomial pairing, fixed-order derivative version of collaborator analytic Gaussian estimate and moment interpolation gives analogous d_ε R^{o(1)} under their stated finite power lower and normalized moment conditions. Still need remaining U_k marked direction and actual conditional products/covariances.

## 3. Remaining exact hidden branch

Normal form residual U_k still includes actual low feedback and common mass term, and real path posterior factors can correlate with it. Likewise E[W^+ W^entrained|Y] is not product of conditional means. Neither this visible correction nor exact isolated rank-one diagonal cancellation pays those. Fixed original drive, all labels/observations preserved; no additional detector exposure, no new integrations, no Gate D PASS.

Contact-term caveat, independently derived: replacing the original raw hidden mark X_k by U_k in the tent IBP *without* accounting for derivative of its visible product is invalid. The density decomposition used above is instead an exact algebraic equality of raw marked expectations before differentiating. If expressing U_k itself via a new marked score tent, include the contact term ∂_i(g X_b X_c) and subtract the matching visible correction; the full marked derivative is equivalent to this density method.
