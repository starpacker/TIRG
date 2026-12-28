# 原 common 双功率 / A parity 的真 passive full generator 热交叉：exact symmetry 与 mixed 密度方向边界

Original finite Fourier physical model, fixed h=.004. True passive full Gibbs, and parity-invariant actual mixture μ_s for symmetry only; no active gap inferred. No physics integration. Complements full resolved mean feedback and slow thin-shell theorem.

## 1. Exact sign+translation cancellation, no conditional all-low restriction

For original two distinct independent measured Fourier vectors b,c (common pair via cubic equivalence), choose torus translation T with phases e^{ib·t}=e^{ic·t}=−1 (both integer independent, solve linear phases; original unimodular pair). For original A sign-invisible three modes the corresponding simultaneous flip exists by its frozen geometry. Let involution R0 be field inversion composed with T (choose half-lattice t for original modes, phases ±1), so R0 acts as +1 on all measured real coordinates. Original sphere, any radial safe H, and conditional rest projection P commute with R0. True passive μ even and translation invariant ⇒ invariant under R0; actual parity mixture ρ_s also invariant (opposite physical drive maps by inversion, translation each). Reversible L_s and passive A commute with R0.

For thermal E_i^HH=.5 Σ_{j+k=i, j,k∈H} X_j X_k at measured i=b or c, field inversion leaves product unchanged, T gives phase(i)=−1, thus E_i is R0-odd. For camera-only q_f,q_g functions (including separate powers), both R0-even, measured derivatives ∂_i q_f R0-even (R0 fixes coordinate). Set U_f=Σ measured_i E_i ∂_i q_f, so U_f odd. ℛ=Bq_g=Q L q_g is even, and full resolved w_t=∫ P_s ℛ (or steady inverse) even. Hence
 **<U_f,ℛ>=<U_f,P_tℛ>=0**,
and measured derivatives ∂_i w_t even. Since ∇_L U_f=Σ E_i Hess_{camera} q_f uses only measured indices, the uncentered low Hess pairing E∇_L U_f·∇_L w_t=0. More generally ∇_H U_f and ∇_H w_t transform with opposite parity as vector fields, so their dot product expectation zero. This is exact for arbitrary full hidden low complement, not just a slow submodel:
 **entire bare high–low leading thermal pairing on two camera-only R0-even inputs vanishes individually.**
No norm/gap/field amplitude needed for this symmetry, only legitimate form/domain. It does not hold for mixed density insertion q_f odd.

At conditional mean level, W_i(x_rest)=E[E_i|all rest] R0-odd but may nonzero as function of hidden rest; after conditioning only measured camera, E[W_i|camera]=0 exact. This is not W_i(x_rest)=0 for every hidden x.

## 2. Pair-only slow passive reduced model: exact W_i zero and full finite-lag estimate even without full gap

If reduced proof submodel retains only measured simultaneously flipped low modes and safe high H (other rest fixed zero), R0 fixes all low x. Then each true ν_x invariant under R0 and E_i odd ⇒ **W_i(x)=0 identically** for measured i, all low amplitudes. Equivalently T x=−x, Gibbs inversion maps ν_x↔ν_-x and E_i inversion-even, translation makes it sign odd. Thus ∂_j W_i=0 in all retained low directions. This is stronger than small planar curl result for this special reduced domain.

For supplied smooth low q_f(s),q_g(s) with bounded derivatives/support as earlier slow theorem (and ∇dot q bounded), U_f(s)=Σ E_i^HH ∂_i q_f(s) is Q-centered exactly, ∇_L U_f=Σ E_i Hess q_f has cheap conditional variance:
 ||U_f||₂+||∇_L U_f||₂≤C√(n/R), with dot U same times M_t. ℛ_g=Bq_g high-centered, ||ℛ_g||≤R√n broad bounded x, or R n small planar. True full passive A=−L (not compressed S) high negative norm for any high-centered X:
 ||A^-1/2 X||≤||X||/(√c R).
Consequently for U and ℛ high-centered,
 **|<U,P_t ℛ>|≤min(1,1/(e c R² t))||U||||ℛ||**,
by writing <A^-1/2 U,A P_t A^-1/2 ℛ>, spectral ||A P_t||≤1/(e t). Similarly
 ||A^1/2 P_t ℛ||≤ min[(2et)^-1/2 ||ℛ||,(et)^-1||A^-1/2 ℛ||].
Integral over [0,h] ≤ C ||ℛ||/R [1+log_+(R² h)], and integrated high-high matrix factor ≤ C R^-2[1+log_+(R²h)]. No assertion full A high-centered subspace invariant or uniform full spectral gap.

For full central leading cross with moving low family, integrate in a as before but directly use A:
 ∫_Δ〈∇_H U_f(h−a−b),∇_H P_aℛ_g(b)〉
 =∫₀^h〈U_f(h−b),ℛ_g(b)〉
 −∫₀^h〈U_f(0),P_{h−b}ℛ_g(b)〉
 −∫_Δ〈dot U_f(h−a−b),P_aℛ_g(b)〉
 −∫_Δ〈∇_L U_f(h−a−b),∇_L P_aℛ_g(b)〉.
Multiply g_R. Instant term zero (conditional W derivatives zero); endpoints/retardation O(n(1+h M_t)(1+logR)/R²), low correction O(h n(1+logR)/R) broad; small planar replace n→n^1.5. For constant q_f in a, low gradient integration uses full w_t energy directly, no log in that piece. However under exact R0-even camera test symmetry §1 every individual bare pairing already zero, so these are merely safe full-resolvent rates for related centered test domains, not needed to prove those exact cancellations. No claim they apply to R0-odd mixed q in full model.

## 3. True mixed parity density direction survives and exact low obstruction

Actual d=(ρ+−ρ−)/(ρ++ρ−) odd under R0 (translation invariant, inversion odd). For R0-even original detector test f, P_t^{L_s}f even. Thus q_f=P_rest(d P_t f) is R0-odd. Conditioning only camera fixes R0, hence
 **P_camera q_f=P_camera(d P_t f)=0** exactly.
But q_f may depend on hidden retained low odd coordinates. R0 acts on Fourier k by −e^{ik·t}; measured modes plus, hidden odd sector includes k=0 and other k with translation phase +1. Not all odd sector high. For measured index i, ∂_i q_f odd, E_i odd, U_f **even**; then full kinetic pairing with even ℛ allowed. More generally for index i of R0 eigenvalue r_i, E_i transforms by −r_i and ∂_i q_f by −r_i, so product even regardless i. No cancellation by bare parity in actual mixed λθ response.

Can separate high odd modes H_- with safe stiffness and conditional BL in passive case, but residual odd low score remains. Conditional mean0 given measured powers does not force high negative norm because low hidden odd (even zero mode) may carry score. Independent physical mass/field compensation fixes only certain scalar responses, not full odd low projection. Actual active ρ_s only weak high gap previously proved; no full passive transfer. Thus original bare two-power thermal cancellation is exact, but does not prove pure J² eliminated: mixed sign density already restores allowed symmetry. A proof must quantitatively control the odd low response on actual reached kernel (not define p from observed ratio) and actual active current dynamics. Zero new integrations, Gate D NOT PASS.
