# True conditional high covariance: algebraically suppressed bulk of a growing low-field sector

Original actual passive high conditional H safe (K_H+r_R≥cR²), sharp outer Fourier cutoff; smooth analytic taper of mixed Hodge primitive (not a change of physical cutoff). Q strictly low measurable with finite L², q,j,k fixed original physical low charges, d=l−q for the source field low l. This extends the exact conjugate pairing in fn_tail_actual_conditional_offdiag to a slowly growing low set. No Gaussian, physical sampling or critical-family conclusion.

For real field, actual conditional high covariance C_{xp}(L)=E_H[(X_x−m_x) overline(X_p−m_p)] is Hermitian and satisfies
    C_{−x−d,−x}=C_{x,x+d}
pointwise at every low configuration by conjugation of retained modes. The domain x,x+d∈H is invariant under x↦−x−d. Actual conditional BL gives C≼diag(K+r_R)^−1, hence |C_{x,x+d}|≤1/(cR²), including offdiagonal.

The actual HS low-field piece of mixed coefficient after the j↔k antisymmetry is proportional to
    Σ_{l∈L} E[Q X_l Σ_{x,x+d∈H} D_x C_{x,x+d}],
    D_x = 1_{x−j∈B_R}χ((x−j)/R)m_{x−j,j}
         −1_{x−k∈B_R}χ((x−k)/R)m_{x−k,k},
with even smooth shell taper χ supported safely away from lower unsafe modes, fixed j,k; m reference primitive only. The diag term l=q is separate.

For each l, pair x with x'=-x-d. Define invariant bulk excluding positions within O(1+|d|) of the sharp outer boundary or lower safe edge where either shift crosses an indicator. On this bulk D_x has leading odd function in x of size O(R^-1) by rational symbol and taper expansion, with even/general residual O(R^-2). The first-order odd part has x-gradient O(R^-2) on safe annulus. Thus
    |D_x+D_{−x−d}| ≤ C (1+|d|)/R²
uniform for |d|=o(R). Real-field covariance symmetry pairs it without any statistical independence. O(R³) retained indices and actual C bound imply for individual l
    |bulk weighted contribution| ≤ C (1+|l−q|)/R · E|Q X_l|.

Choose a growing low subband L_ε={l: |l|≤R^ε}, 0<ε<1/5. There are O(R^{3ε}) lattice modes, and prior true radial E Z=O(R). Cauchy in probability and over l yields
    Σ_{l∈L_ε} E|Q X_l| ≤ ||Q||₂ √(N_ε E Z)
      = O(R^(1/2+3ε/2) ||Q||₂).
Hence
    **total smooth bulk low-subband offdiagonal ≤ C R^(−1/2+5ε/2) ||Q||₂.**
This genuine decaying power is for the coefficient ledger before physical u_R g_R² (constant along original physical scaling), and cannot by itself establish relative pJ unless actual ||Q|| normalization is paid. It is stronger than an O(√R) raw total absolute trace and does not assume actual angular isotropy.

Boundary accounting: actual sharp mask discontinuity D=O(1) lives on fixed-width outer strips O(R²). The pairing-invariant bulk excludes additional thickness O(1+|d|); away from genuine sharp mask strips D=O(R^-1), leaving weighted extra smooth-rim price O((1+|d|)/R) E|Q X_l), of the same order as bulk, not a new surface leading power. At l=0, d=−q=−(j+k), both masks/taper swap exactly under x'=q−x; prior companion proof strictly removes the leading sharp outer term there as well. For other l, genuine O(1) boundary mask term does NOT automatically cancel. No unproved bound on it, outer Pq diagonal, intermediate l>R^ε, high centered third cumulant or conditional means is used.

Thus actual bulk low-subpower sector has algebraic decay even when global low mass negative, only safe high conditional convexity. Full original critical-family source and score-weighted high Q not covered. This makes the remaining dangerous low offdiag part primarily an explicit surface term, plus non-low sources. Gate D remains open; no simulation or confirmation.
