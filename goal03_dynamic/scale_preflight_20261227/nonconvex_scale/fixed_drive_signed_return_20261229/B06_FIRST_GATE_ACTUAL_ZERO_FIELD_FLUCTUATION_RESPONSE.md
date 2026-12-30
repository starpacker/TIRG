# First critical gate: actual fluctuation-response correction at zero field
2026-12-30 original continuous fixed-drive zero-field M1. Distinguish the connected fluctuation χ=V Var q from the physical conjugate-field susceptibility, which need not coincide in a driven stationary law. This is an exact response test, not a proposed change of the physical field or new acquisition.

For a hypothetical infinitesimal additive field h in the original q drift (physical s units), keep original stationary generator L at h=0. Perturbation is h∂_q. Let W=q−m, S=EW², f_λ=(λ−L)^−1 W for λ>0, C_λ=E[W f_λ], and define actual discounted linear response \mathcal R_λ=E ∂_q f_λ. This is the Laplace-integrated impulse response at zero field (from the Duhamel generator derivative), not a new stationary law at h≠0. Finite-dimensional smoothing and actual moments justify the weak derivative; use smooth bounded approximations of W if necessary.

Write j=b_q−V^-1 ∂_q logρ, the true stationary probability-current velocity. By integration by parts,
$$
 \mathcal R_\lambda=-V E[f_\lambda(Lq-j)].
$$
Stationary product rule gives
$$
 E[f_\lambda Lq]+E[W Lf_\lambda]=-2V^{-1}\mathcal R_\lambda,\qquad
 E[W Lf_\lambda]=\lambda C_\lambda-S .
$$
Combining:
$$
 \boxed{\mathcal R_\lambda=V(S-\lambda C_\lambda)-V E[f_\lambda j].}
$$
The last term is exactly a physical current-response correlation:
$$
 E[f_\lambda j]=E[W(t)\int_0^\infty e^{-\lambda u}j(t-u)\,du]
$$
by stationarity, not a density score surrogate. Hence
$$
 |\mathcal R_\lambda-V(S-\lambda C_\lambda)|
 \le V\sqrt{S\,E|\int_0^\infty e^{-\lambda u}j(t-u)du|^2}.
$$
At λ=1 the first term is V times the actual q band-pass variance from 760439c, and the correction ≤√(χ VP(j)). At zero drive or any reversible law j=0, the equilibrium fluctuation-response equality is recovered. At λ→0, if the actual stationary derivative and integrals exist and the resolvent limit is justified, the true static susceptibility to h is χ−V∫_0^∞E[j(0)W(t)]dt. The finite-λ identity is proved here; do not take λ→0 uniformly across criticality without the actual long-time bounds.

For a genuine critical-point claim it is not enough to identify χ with the response to a conjugate field by nomenclature. If χ→∞ but true static response stays bounded, the long-time current correction must cancel χ; that is an alternative non-equilibrium large-fluctuation mechanism, not independent confirmation of the expected equilibrium-type critical fixed point. Conversely proving the correction is o(χ) certifies that χ growth transfers to actual conjugate response. This gives the exact independent response debt, complementary to the independent physical spectrum-width test.

The previous separately authorized static conjugate-field calibration is not the original zero-field branch. In that protocol H_eff=κ^(5/2) H_phys, κ=R/3; converting to original s-time drift h=H_eff/R^(5/2)=H_phys/3^(5/2). The historical preliminary physical centers H_phys≈−1.99,−1.98,−2.18 at R3/4/5 would thus correspond to about −.128,−.127,−.140 in s units, not a growing engineering-unit field. These were development centers with failed or incomplete independent validation; they do not prove a nonzero critical counterfield at infinite size and cannot be used to declare the original zero-field path noncritical. A rigorous lower bound away from h=0 on the actual critical counterfield, or a verified original critical family with independent response, would resolve that alternative. No new field perturbation or movie has been run here.

Gate D and first critical gate still OPEN.
