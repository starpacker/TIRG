# Original M1 active rotational equivariance and actual trace-free charge tensor

Audit `tirg_actual_rotation_commutator/REPORT_ZH.md` and `tirg_actual_triad_angular_joint/REPORT_ZH.md` PASS. Radius |x|²=2U, n complete sine/cosine quadratures, Σe_i²=n, spherical Eφ_L²=2U and Eφ_L⁴=12nU²/(n+2); all quartic potential coefficients and full outside-force gradient commutator correct. Homogeneous angular chain uses d(2−d)/(2U), harmonic diffusion −d(d+n−2)/(2U), n8,d3 gives −27/(2U). Fixed-R cutoff domain (U^-p p<n/2) not R-uniform. Original true stationary active arm, actual g_R,u_R, no integrations.

## 1. Exact O(n)-equivariant active drift including outside force

Let β(φ)=9 P|∇_space φ|², φ=φ_L+φ_H, x coordinates selected fixed complete Fourier pairs, y rest (including zero coordinate). Orthogonal group acts on x alone, leaves y fixed; average vector field equivariantly by pulling back outputs and rotating inputs, mathematical operation on actual β (not model alteration).

The three quadratic components are HH, LH, LL. In low output: HH independent of x and LL quadratic both annihilated by inversion in equivariant average; LH linear T(y)x, T_ij=18∫ e_i ∇e_j·∇φ_H, average scalar tr(T)/n x. But trT=18∫∇φ_H·Σ_i e_i∇e_i=0 pointwise sum identity, so **entire low active equivariant output is zero**. In outside output: HH unchanged, LH odd in x averages zero; LL average at fixed U uses E_sph x_i x_j=(2U/n)δij, hence 9(2U/n)Σ|∇e_i|²=2U Kbar constant in space (full cosine/sine pairs, K_i=9|i|²). Thus exact equivariant part

**β_eq=(0, P_H(9|∇φ_H|²)+2U Kbar e0).**

Outside zero coordinate exists in original mode set; if not retained outside, replace e0 by its outside projection. This retains genuine original outside force; β_an=β−β_eq, [Ω,β_eq∇]=0 for every analysis rotation. No actual dynamics replaced by group average.

For Ω=(Ax)·∇ with constant low skew A, actual bracket vector
 [Ω,β∇]=18P(∇φ·∇φ_{Ax})−(A P_Lβ,0).
First term contains the full outside derivative. For fixed selected charges, ||∇φ_{Ax}||∞≤C_A |x| and ||∇φ||₂≤CR√Z (Z=||φ||₂²), hence its norm ≤C_A R|x|√Z. Actual active original envelope gives ||Z||p=O(R), |||x|||p=O(√R), |g_R|=O(R^-1/2); first term times g_R is O(R^{3/2}) in each fixed Lp. The low-output rotation of β can cost O(g_R R² Z)=O(R^{5/2}), from genuine high-high forcing into fixed low charges. Thus one power saving in active derivative term, but no assumed small angular low force. All true stationary moments from recovered score.md, no passive conditional substitution.

## 2. Trace-free mixed quartic tensor: exact charge structure and true bounds

M_ij=∫φ_H²(e_i e_j−δij). Finite selected charge list, all scalar factors Cij=e_i e_j−δij uniformly bounded, zero spatial mean. Hence M contains only fixed nonzero Fourier coefficients of φ_H² (exact convolution with true sharp retained set), tr M=0 pointwise. Deterministic finite-n norm inequalities:
 ||M||F≤C_n Z_H,   ||∇_H M||HS≤C_n√Z_H,
where Z_H=||φ_H||₂². Second follows ∂_{y_l} M_ij=2∫e_l φ_H Cij and Bessel over actual outside coordinates. No uniform sharp-ball Lp projection assumption needed. Actual score.md fixed moments imply ||M||p=O(R), ||∇M||p=O(√R). For positive-volume H, available inverse-moment bound Z_H^-p gives corresponding joint normalized ratios bounded; not negative power for M/Z_H (indeed deterministic quotient bounded).

Translation invariance of genuine stationary ρ (uniqueness from nondegenerate finite-R confining diffusion) implies **E[M | U]=0**, and more generally E[M A]=0 for any integrable translation-invariant scalar A, since each Fourier charge is nonzero. In particular total-power reached messages P_t W and P_t†W are translation invariant. This does not imply E[x^T M x | U]=0 because x factors carry matching opposite charges. Same issue for angular gradient contractions in actual signed response; actual conditional active law need not be Gibbs and may have neutral low-high correlations. No fixed nonzero-charge variance suppression from charge selection alone.

Mixed anisotropic potential Hmix=(u/4)xᵀ M x. Rotational derivative ΩHmix=(u/4)xᵀ(MA−AM)x (choice A convention), and exact low/outside force derivative bound
 ||∇Ω Hmix||≤C_A u (|x| ||M||F+|x|²√Z_H).
Using actual available moments and u=R/3, this is O(R^{5/2}), not subleading to full drift. Needed further price is actual joint nonzero-charge tensor/angular reached product (or strictly smaller normalized variance under actual active law), not trace or unconditional mean. All constants finite selected low charge set, actual original R varying. No Gate D pass, no sampling.
