# B06 — actual filtered H_m: sum of all contracted shell conditional variances pays only O(1/V)
2026-12-30. Original fixed physical drive, original continuous stationary law, no extra physical observations. Uses collaborator B02 true conditional history concentration and Agent3's local-gradient variance version (a114920b9a20c5530f96e5ee2ec9af7440d091f0, feedback/movable.md), and the mathematically extended interior shell scope 0f60734 (or restrict to the previously certified outer annulus). This is a *simultaneous summed conditional-variance* theorem, not the unproved variance bound for the union. 

## 1. Exact all-shell conditional Dirichlet budget
Let the disjoint nonzero-mode shells P_j, j=1..J, satisfy uniform actual contraction, thin-shell geometry and uniform constants of the cited conditional history theorem. Take fixed-width shells, so J=O(R). The B10 outer annulus provides a nonempty family; the rescaled interior scope supplies many more individual shells provided its same geometry and uniform constants are retained. On the original stationary path let L_j(t) be the σ-field of the full complement of P_j up to physical time t, and Π_j(t) the actual conditional expectation. It is not a fixed clamped Gibbs law and makes no independence assumption across shells. Set H=H_m=aG−mA/6−C/18 with actual m, use D₀=1/V.

The collaborator local-gradient theorem gives, from its smooth tilt and true coupling, for each H
 V E Var(H(t)|L_j(t)) ≤ (1+O(1/log R))/κ · E||P_j∇H(t)||²+O(R^-∞).
It applies because H is a polynomial with its values and first two derivatives bounded by fixed polynomials of R and field norm; actual radial moments pay cutoffs. Uniform constants across any disjoint family in the proof allow summation over polynomially many shells. Most importantly it retains the actual gradient weights, not the loose separate Lipschitz fee per shell. Orthogonality of P_j and the exact derivative
 ∇η H= −2aD_sp²η−(m/3)η−Π_H η²/6
 yield E||∇H||²=O(1) from the true radial fourth moment. Hence
 **Σ_j E Var(H(t)|L_j(t)) ≤ C/V.**
No need to select a single movable shell: the individual residual budgets have a true simultaneous sum. This uses conditional centering on a different σ-field for each summand; it is not a tensorization assertion.

## 2. Apply the sum directly to the true target exponential-filtered source
At time 0 write U=∫₀∞e^(-u)δH(−u)du, so EU=0, EU²=P(H). Let Π_j=Π_j(0), Q_j=I−Π_j. Since L_j(−u)⊂L_j(0), conditioning on the latter only lowers residual L². By Jensen for the probability kernel e^-u du, actual stationarity and nested conditional projection,
 ||Q_j U||₂² ≤∫₀∞e^-u ||Q_j δH(−u)||₂²du
 ≤E Var(H(0)|L_j(0)).
Therefore the actual filtered target satisfies
 **Σ_j ||Q_j U||₂² ≤ C/V**.
This bound is on the original spectral power source, not on an instantaneous force proxy and not only a fixed-lag derivative. In any candidate with χ=VS→∞, round5 1+VP(H)≍χ thus gives
 Σ_j ||Q_j U||₂²/||U||₂² = O(1/χ).
Consequently each eligible individual shell is asymptotically unable to carry a significant fresh posterior innovation of that critical filtered source. The issue is exactly the collective old history beyond those individually paid residuals.

## 3. Hilbert-space collective gap and common-history dichotomy
Define the positive self-adjoint finite sum G_HB=Σ Q_j on the actual path Hilbert space. It is the unnormalized block conditional-resampling Dirichlet generator, a mathematical operator; no physical resampling or experimental protocol change is performed. Its kernel C=intersection_j Range Π_j is the common measurable subspace, with orthogonal projection Π_C. It contains all unremoved-mode histories (including q), but need not equal them unless actual conditional support/irreducibility is proved. Do not assume that equality.

Our result is the exact actual Dirichlet bound ⟨U,G_HB U⟩≤C/V. For any λ>0, let E_λ be its spectral projector to [0,λ]. Then
 **||(I−E_λ)U||²≤C/(V λ).**
Along χ→∞, choose λ=χ^(-α), 0<α<1. The normalized source power outside this almost invariant collective sector is O(χ^(α−1))→0. This is a precise spectral localization of the actual critical source in the path-space resampling operator, not in physical frequency; the two spectra are distinct.

If the actual operator has gap λ_* on C^⊥, then
 P(H)≤||Π_C U||²+C/(V λ_*).
Thus an actual uniform common-history variance O(1/V) and uniform positive collective gap exclude χ divergence in the round5 window. Conversely if P(H) grows ≍S and common projection is o(S) (squared norm), the collective resampling gap must satisfy λ_*≤C/χ from the normalized Rayleigh quotient of U−Π_C U. This yields a quantitative obstruction to treating contracted shells as independent. If the common projection itself grows, the proof must instead control this old low-history response. The zero coordinate W=q−m lies in C since shells are nonzero, so the signed cross E[W U] equals E[W Π_C U] *exactly*. By the prior signed critical response theorem genuine slow susceptibility divergence forces ||Π_C U||²≳S directly; that branch cannot be paid by fresh shell resampling at all. A fast χ-divergent branch may instead activate the collective gap.

## 4. Explicit pairwise angle sufficient condition for the actual collective gap
This is an optional concrete route, not presumed. For two actual projections Π_i,Π_j, let c_ij∈[0,1] be their Friedrichs angle cosine after removing the common intersection (equivalently the cosine for complementary projections Q_i,Q_j; this follows from the standard two-projection principal-angle decomposition or can be proved using the singular values on the orthogonal complements). A direct inequality is
 Re⟨Q_i f,Q_j f⟩ ≥−c_ij ||Q_i f|| ||Q_j f||.
The common-range contribution is nonnegative; the remaining terms are bounded by the angle definition. If actual Σ_{j≠i}c_ij≤1−ε uniformly for all i, then
 ||G_HB f||²=Σ||Q_i f||²+2Σ_{i<j}Re⟨Q_i f,Q_j f⟩≥ε Σ||Q_i f||²=ε⟨f,G_HB f⟩.
By spectral calculus every positive spectral component is ≥ε, so the gap on C^⊥ follows. Pairwise angles must be for the *actual whole-history* conditional distributions; conditional support and true long-time correlation matter. One cannot substitute an instantaneous Gibbs angle or Gaussian reference. This criterion can also be tested only on the source-relevant subspace, if an invariant subspace is proved. It avoids asserting joint convexity merely from individual contraction.

## Next physical priority
In the genuine slow critical case the static signed response already forces the common history component to be large; so the higher-value direct proof is to bound its true signed covariance with W (or prove it grows), not just optimize a shell-space gap. In the remaining fast branch, actual collective angle/gap and the true current resolvent are alternatives. The summed filtered budget paid here prohibits the fresh-shell part from explaining any χ growth. No new data, confirmation still sealed, Gate D OPEN. The original ξ and physical clock remain independent.
