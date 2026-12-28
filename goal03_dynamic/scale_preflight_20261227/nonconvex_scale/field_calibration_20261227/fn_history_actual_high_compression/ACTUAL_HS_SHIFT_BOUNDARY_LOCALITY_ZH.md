# Actual physical-scale Helffer–Sjöstrand locality：精确 shift commutator 与 boundary trace criterion

数学-only，真实 passive high conditional μ at low x=0, sharp H shell αR≤|k|≤R, η≥cR², physical u/R=ũ bounded, r/R²=r̃ bounded. No Gaussian assumptions and no sampling. Inherits `PHYSICAL_SCALE_CONDITIONAL_LOCALITY_CRITERION_ZH.md`. Here derive a more specific Fourier criterion than full spatial cumulant absolute tightness. Does not prove actual boundary trace estimates.

## 1. Bounded-u root result independent check

For root's nonconstant fixed charges SD, lost shifted high shell legs lie in boundary of O(R²) Fourier modes, pointwise variance of their Gaussian-concentration linear projection ≤#boundary/η=O(1), while y pointwise variance O(R). Thus E∫y² y_boundary²≤O(R) (Cauchy on fourth moments, no independence). BL for nonzero quadratic Fourier charge gives Var((y²)_k)≤C E||y||²/η=O(R^-1); O(R²) boundary charges imply expected sum O(R). The boundary cubic derivative is a sum of products y y_boundary and boundary projection y², each norm² O(R); BL yields boundary cubic variance O(R^-1). This confirms the stated bounded-u lost-shift power counting; at physical u~R these alone do not suppress all quartic terms.

## 2. Physical scale exact HS formula

ψ=y/√R, V=R³, normalized Fourier basis on the rescaled torus (multipliers K'=K/R²). Gibbs energy U_ψ=V[<ψ,(K'+r̃)ψ>/2+ũ∫ψ⁴/24], integrals normalized. On real coefficient vector fields define

    D=(−L_ψ+Hess_ψ U_ψ)/V
      =−L_ψ/V+K'+r̃+(ũ/2)P M_{ψ²}P,
    D≥c I.

All complex shift expressions are complexifications with Hermitian pairings; actual covariances use charge a and −a. True Helffer–Sjöstrand on smooth polynomial forms:

    V Cov(F,G)=E<∇F,D^-1∇G>.

Let S=P M_{e_a}P be partial shift by a fixed external integer charge. Scalar −L_ψ commutes with S (constant coefficient-index matrix). K' commutator norm≤C_a/R. Since multiplication of scalar fields commutes in full function space, exact quartic identity with Q=I−P:

    [P M_{ψ²}P,S]=P M_{e_a} Q M_{ψ²}P−P M_{ψ²} Q M_{e_a}P.

This is the **only** interacting obstruction in the shift resolvent commutation, and it is a thin sharp boundary, not generic unknown bulk. Gap alone does not say its matrix element is small.

For Z_a=∫ e_a ψ² and O_a=∫ e_a ψ K'ψ,

    ∇Z_a=S ∇Z_0,
    ∇O_a=S ∇O_0+[K',S]ψ.

Errors O(R^-1) in L² because E||ψ||²=O(1). Put f=∇O0,g=∇Z0,w=D^-1 g,z=D^-1 S f. Then exact identity

    <Sf,D^-1 Sg>−<f,D^-1 g>
      =<z,(S D−D S)w>+<f,(S* S−I)w>.

All brackets in L²(μ;coeff); S D−D S mathematical commutator on forms. Last boundary source term O(R^-1/2): S*S−I is negative projection on lost O(R²) modes; f=2K'ψ and E|ψ_k|²≤C/V, so source boundary norm O(R^-1/2); ||w||≤C. Kinetic term O(R^-1). For quartic commutator, Cauchy in weight ψ² yields absolute ≤

    (ũ/2)[ ||ψ Q M_{e_a}* z||_2 ||ψ w||_2
            +||ψ z||_2 ||ψ Q M_{e_a} w||_2 ].

HS energy gives ũ||ψ w||²≤C, ũ||ψ z||²≤C (nonnegative Hessian potential; base K'+r̃ ≥c), and ||w||,||z|| O(1). Therefore sufficient true low 2pt locality condition is the two **weighted boundary traces**

    ũ E∫ψ² |Q M_{e_a} w|²=o(1),
    ũ E∫ψ² |Q M_{e_a}* z|²=o(1).

Then V Cov(O_a,Z_-a)−V Cov(O0,Z0)=o(1). This is a concrete narrower target than arbitrary spatial absolute L1, only actual conditional Poisson gradient directions. The small number of boundary indices does not establish these traces: w,z are solutions of random Hessian+generator and may concentrate there. A projected energy equation for boundary w has cross coupling P_boundary Mψ² P_bulk w not known small; global HS energy alone doesn't remove it.

## 3. Cubic gradients: source boundary defect paid

For C_a=∫e_a ψ³, ∇C_a−S∇C0=3P M_{e_a}Q(ψ²). This Fourier mismatch only includes O(R²) nonzero charge near boundaries. For nonzero mode k, E (ψ²)_k=0 by translation invariance and BL in ψ-coordinates gives E|(ψ²)_k|²≤(cV)^-1 E||∇(ψ²)_k||²≤C/V. Thus squared L² defect O(R²/V)=O(R^-1), no Gaussian independence. Same HS shift argument applicable to covariance of quadratic/cubic composites with their corresponding resolvent sources, conditional on their weighted boundary traces. At x=0 parity odd cross correlations zero; derivative requires next section.

## 4. Exact normalized third cumulant HS derivative

For normalized F,G,C, use passive potential perturb U_t=U+V t C (finite R derivative at0, cubic perturb stabilized by quartic or interpreted as polynomial tangent). D'_0=∇C·∇_ψ+Hess C since scaling 1/V and derivative potential V C cancel. Define w=D^-1∇G,z=D^-1∇F. Differentiating true HS identity and true normalized measure gives

    V² cum(F,G,C)= V Cov(∇F·w,C)+E<z,D'_0 w>.

First term also exactly = E< Hess F w+(∇w)^*∇F,D^-1∇C >, applying the same HS formula to scalar ∇F·w. This uses elliptic smoothness/localization; if any form domain unproved, treat identity via bounded compact truncations and pay derivative limit. For F=O_a, G=C_p, C=C_q this is desired normalized physical three-point susceptibility. Shifted source defects are now explicit (quadratic O(R^-1), cubic O(R^-1/2)); additionally need weighted boundary traces for corresponding w,z and differentiated resolvent sources, and the contracted field Jacobian (∇w)^*∇F. Global HS energy supplies V^-1 E||∇w||²≤C, not O(1) for contraction; a differentiated tensor Witten resolvent would need new estimates. The Hess C multiplier also contains ψ (not bounded deterministically), shift commutator again projector boundary. Thus no claimed 3pt locality or uniform susceptibility from gap alone.

Conclusion: actual physical-scale locality reduces to explicit sharp-boundary, weighted conditional Poisson-gradient traces and differentiated tensor estimates; source and kinetic errors are already suppressed. This is an actionable necessary residual rather than a generic rephrasing of unknown spatial cumulants. Does not imply actual Jp dominance or Gate D. No new samples.
