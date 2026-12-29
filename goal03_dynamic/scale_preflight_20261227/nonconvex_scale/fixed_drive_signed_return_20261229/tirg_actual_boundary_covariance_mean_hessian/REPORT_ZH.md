# Actual thin outer-strip conditional covariance: trace-close to mean Hessian inverse (not Gaussian)

A distinct critical high-shell step. Work in original physical normalization ψ=X/√R, V=R³, ũ=u_R/R=1/3 and actual sharp Fourier cutoff. Choose a symmetric outer boundary band B of fixed integer width (or bounded number of fixed shifted caps); N_B=O(R²), n_B=N_B/V=O(R^-1). Condition on ALL remaining modes L, true interacting conditional passive Gibbs, Hess_B U_phys≥cI on the safe outer band, with c uniform positive under the stated actual scaled mass envelope. This is mathematical conditioning, not a new physical protocol. It addresses the boundary conditional covariance component, not the whole broad-high covariance or actual nonzero-drive law.

## 1. Exact constant-vector Witten Schur identity

At fixed L let D=−L_B/V+H, H=Hess_B U_phys=a_B+(ũ/2)P_B M_{ψ²}P_B, where actual conditional generator in ψ coordinates has stationary law exp(−V U_phys). D≥cI. On Hilbert space of vector functions put C = constants (one coordinate vector per B mode) and Q=mean-zero vector functions. Actual Helffer–Sjöstrand identity gives the compressed constant block
    P_C D^-1 P_C = V Cov_B(ψ_B) = G.
The constant compression P_C D P_C=M=E_B H. Let B0=QDP_C=(H−E_BH)P_C since differential part kills constants. Exact Schur complement on C (uniform high positive gap)
    G^-1 = M−Δ,    Δ=B0* (QDQ)^-1 B0 ≥0,
    0≤Δ≤c^-1 E_B[(H−E_BH)^2].
Both M and G^-1 ≥cI. Thus G≥M^-1, and trace difference satisfies
    0≤Tr(G−M^-1) ≤ c^-2 Tr Δ ≤ c^-3 Tr E_B[(H−EH)^2].
Proof trace difference Tr[G Δ M^-1], which after cyclic order and positivity can instead be bounded by integrating along M−tΔ≥cI:
    Tr(G−M^-1)=∫₀¹ Tr[(M−tΔ)^-1 Δ (M−tΔ)^-1]dt ≤c^-2 TrΔ.
No commutation or Gaussian assumption.

## 2. True conditional centered fourth moments give small relative boundary trace deficit

Write conditional ψ(s)=barψ(s)+ζ(s), E_B ζ=0, evaluation-vector norm² N_B. Strong convex Poisson gradient gives variance ≤N_B/(cV)=n_B/c and centered fourth ≤3(n_B/c)^2 for any real spatial evaluation. This bound follows from cond Poisson gradient and exact fourth-moment IBP, not coefficient comparison of mgf. Consequently
    Var_B(ψ(s)^2) ≤ 8 barψ(s)^2 (n_B/c) + 6(n_B/c)^2,
using centered L² triangle or elementary (a+b)^2. The Hess fluctuation is (ũ/2)P_B M_{ψ²−Eψ²}P_B. Projection contraction and complete real Fourier basis diagonal ∑ e_i(s)^2=N_B give
    Tr E_B[(H−EH)^2] ≤ (ũ²/4) N_B ∫ Var_B(ψ(s)^2) ds
      ≤ C N_B [ n_B ||barψ||₂² + n_B² ].
Therefore
    **Tr(G−M^-1) ≤ C N_B n_B (1+||barψ||₂²).**
Return to original engineering X_B=√R ψ_B:
    G=R² Cov_B(X_B),  M in physical normalized stiffness,
    **Tr[Cov_B(X_B)−R^-2 M^-1] ≤ C (N_B/R²) n_B (1+||barψ||₂²).**
Since N_B=O(R²), n_B=O(R^-1), error is O(R^-1)(1+||barψ||₂²) for the full boundary covariance matrix. Actual positive semidefinite trace difference is not a nominal fit. True unconditional radial moments give E||barψ||₂²≤E Z/R=O(1). For low test Q with finite L², E[|Q|(1+||barψ||₂²)]≤C||Q||₂ by actual E(Z/R)^2=O(1). For a fixed nonzero low power S_q as weight, the stronger radial-tail plus P_q≳R^-2 gives E[S_q(1+||barψ||₂²)]≤C P_q. Consequently the weighted boundary covariance error is O(R^-1||Q||₂), or O(R^-1 P_q) for low power. This bound covers signed bounded matrix trace weights as well: |Tr T E_deficit|≤||T||op Tr E_deficit because deficit PSD, even if T non-Hermitian. In particular fixed Fourier shift/mask with operator norm≤1, and any finite combinations, are allowed.

This is a genuine positive power reduction for the centered conditional covariance on the actual fixed-width outer strip. Leading diagonal trace has order O(1) before low factor; error O(R^-1). No claim replacing actual conditional law by a Gaussian, just exact covariance comparison with the INTERACTING conditional mean Hess. M includes true conditional mean squared and pointwise variance, not a scalar mass.

## 3. What this buys in sharp-mask source ledger, and what it does not

When broad high H conditional covariance has an x,p boundary subset, condition further on the complement of B. Exact total covariance (for a strictly low weight Q that is measurable under this further conditioning):
    Cov_H(X_x,F)=E[Cov_B(X_x,F)|L_old]+Cov_H(E_B X_x,E_B F).
For fixed low field part F=2Σ X_l X_p of the quadratic source, with x,p both in B and X_l outside B, the first term uses the true conditional boundary covariance just paid. Weighted masked shift trace may therefore be evaluated via R^-2 M^-1 with error O(R^-1 ||Q X_l||₂) (or sharper actual positive low weight bound). Pairing with only one boundary index and one interior index, conditional mean covariance, and third centered high cumulant need separate treatment. Enlarging B by any finite number of fixed shifts still N_B=O(R²), so geometric union/overlap incidence does not spoil the trace error. For slowly growing width R^ε, error O(R^{2ε−1}) before source factor (N_B/R²=O(R^ε), n_B=O(R^{ε−1})).

Thus the difficult actual weighted boundary offdiagonal trace can, in this narrower conditional component, be reduced to analyzing a deterministic (given remaining field) Fourier compression of the actual conditional mean Hessian inverse. That operator is still high-dimensional and nonlocal under sharp mask. No proof of scalar angular profile, no neglect of mean covariance, no treatment of Q=s_J P if high dependent, no uniform active inverse. The old broad conditional HS and high–low Schur residual cannot be replaced by this boundary-only proof. Nevertheless it gives an exact positive power comparison for a source that previously required uncontrolled actual six-point correlations. No physical acquisition, no confirmation, Gate D not passed.

## 4. Further true thin-strip reduction: conditional mean Hessian to Hessian at the true conditional minimizer

The bounded high Hessian lower also gives a deterministic conditional saddle comparison (not replacing Gibbs by Gaussian). For each fixed complement x, let y_*(x) be the unique minimizer of actual conditional physical U(x,y) over B, guaranteed by strong convexity c>0. Let m=E_B y and barψ=x+m, ζ=y−m. The true conditional mean drift vanishes:
    0=E_B ∇_B U
      =∇_B U(x,m) + (ũ/6) P_B [3 barψ E_B ζ² + E_B ζ³].
Linear kinetic/field terms commute exactly with mean. The centered pointwise variance≤n_B/c, absolute third moment≤(E ζ⁴)^(3/4)≤C n_B^(3/2). Thus
    ||∇_B U(x,m)||₂ ≤ C(n_B||barψ||₂+n_B^(3/2)),
    **||m−y_*||₂ ≤ C n_B (1+||barψ||₂)**
by strong monotonicity against zero force at y_*. This is physical ψ L², no unproved smallness of m itself.

Let ψ_*=x+y_*. The difference m−y_* is supported on B, so Fourier Bernstein
    ||m−y_*||₄ ≤ N_B^(1/4) ||m−y_*||₂.
For fixed-width B, N_B=O(R²), n_B=O(R^-1), hence
    ||m−y_*||₄ ≤ C R^-1/2 (1+||barψ||₂).
Actual conditional f=E_B ψ²=barψ²+E_B ζ², therefore
    ||f−ψ_*²||₂ ≤ ||m−y_*||₄(||barψ||₄+||ψ_*||₄)+||E ζ²||₂
                 ≤ C R^-1/2 (1+||barψ||₄²).
Actual conditional Jensen ||barψ||₄⁴≤E_B ∫ψ⁴, and unconditional physical quartic moment E∫ψ⁴=O(1) (actual passive radial virial with r_R bounded below and E Z=O(R)). Thus for any genuine low measurable Q in L², weighted error E|Q| ||f−ψ_*²||₂≤C R^-1/2 ||Q||₂.

Both M=a_B+αP_B M_fP_B and M_*=a_B+αP_B M_{ψ_*²}P_B are ≥cI; inverse identity and projection HS bound yield for bounded matrix weight T,
    **R^-2 E|Q Tr[T(M^-1−M_*^-1)]| ≤ C R^-1/2 ||Q||₂ ||T||op.**
Combined with centered actual covariance trace O(R^-1), the boundary centered covariance can be evaluated using the true conditional minimizer Hessian with positive-power trace error. The minimizer depends nonlinearly on the remaining actual field, is NOT a Gaussian reference or a fixed zero background. Its derivative D_x y_* = −H_BB(ψ_*)^-1 H_BL(ψ_*) on the actual strong convex conditional chart gives a specific mean-response operator for the remaining conditional-mean covariance, but that covariance is not paid by the approximation. This reduction is suitable for applying the Fejér/finite-routed-mask evaluation in tirg_actual_boundary_toeplitz_reduction to ψ_*² as well. No bound relative to tiny p_R is asserted without independent physical source normalization; whole high/active and critical Gate D unchanged.
