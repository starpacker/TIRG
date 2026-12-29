# Original actual B angular detector audit: true hidden ordinary pair slope and radial coexistence lower

Audit `tirg_actual_B_angular_detector_inverse/REPORT_ZH.md` PASS. For diagonal A,Σ and t<1/(2λmax Σ^{1/2}AΣ^{1/2}), direct Gaussian integration of v_{t,ℓ} gives e^{-tQ+ℓ·x}; exact polynomial differentiation and truncated Gamma integral/upper incomplete Γ residual correct. Actual detector L² moments finite at fixed t interval below singular threshold, no x Gaussian reference. Highest angular source singularity Q^-1 and squared integrability (six real coordinates p<3) fixed R only. For weighted w=√U/(1+4r_c)^1.5, m_Q(c)≥3c(1−c)−1/4 exact (equality c≤1/2; otherwise c(1−c)≤1/4). Thus E_w c(1−c)>1/12 sufficient positive lower of direct source, not hidden correction.

Audit `tirg_actual_B_visible_parity_mass_free` §4: β_triangle divergence0; radial subtract (72Z/U)x has divergence504 Z/U. Weighted IBP sign positive geometric term, true G angular score retained. Kinetic 648−144Kbar correct. Pure quartic Q(r)=72Σr_i²−54r_e−36r_b+18r_c, minimizing via Lagrange gives (13/24,5/12,1/24), value −39/4; convex maximum at pure c gives90. No pure quartic universal sign. No new physical data.

## 1. One rigorous finite-power actual coexistence moment bound

Use actual fixed-drive stationary score moment `prior/thermal/score.md` of recovered collaborator proof: for any fixed m real coordinates, ||s_I||₁≤ C√m R, and E U≤C R. Same for ρ_s mixture. Let A=S_c (two real modes), B=S_e+S_b (four real). Real pair powers half squared norm. For group radial Z_I and p=1/2, regularized IBP gives
 (m−1) E(Z_I+ε)^−1/2 ≤ E[(Z_I+ε)^−1/2 sqrt(Z_I)||s_I||] ≤ E||s_I||.
Let ε→0. Thus E_s A^-1/2, E_s B^-1/2≤C R (m=2,4 both >1). Choose a fixed a0>0 small enough such that P(A<a0 R^-2) and P(B<a0 R^-2) both ≤1/8 via Markov. Choose C0 large so P(U>C0 R)≤1/8. Joint event E has probability≥5/8, no independence assumption. There c(1−c)=AB/U²≥min(A,B)/(2U)≥a0 R^-2/(2U). Weight w=√U/(1+4c)^1.5≥5^-1.5√U. Consequently
 E_s[w c(1−c)]≥c_* R^-2 E_s[1_E/√U]≥c' R^-5/2,
 and E_s w≤sqrt(E U)≤C√R. Hence

**E_w[c(1−c)]≥c'' R^-3.**

This is one genuine uniform finite-power lower for coexistence of the actual three visible amplitudes, not a Gaussian moment. Far too weak for >1/12 direct sign criterion; existing envelope admits two modes of power order R and third order R^-2, so no fixed radial fraction lower by these estimates. No claim actual model has such imbalance; simply missing bound. Hidden residual must still be paid even if direct source positive.

## 2. Actual hidden ordinary pair h=P_L φ_H² conditional response

Fix actual stationary mixture ρ_s, x six visible coordinates, y other modes. h_i(y) each nonzero visible charge ordinary high pair. Translation invariance yields E_s[h_i|entire noisy B power movie]=0 (also d-weighted) by rotating all complex fields/noise simultaneously while preserving powers; actual full complex B phases not invariant under these translations, and h_i times matching visible gradient neutralizes charge. Conditional h̄_i(x)=E_s[h_i|x] may be nonzero. Existing global moments give ||h_i||p≤C E-moment scale R, no conditional Gibbs needed.

For actual visible score s_x=∇_x logρ_s(x,y), differentiate normalized conditional integral, giving exact ∇_x h̄_i=Cov_s(h_i,s_x|x). Cauchy implies (for real h_i; sum components for complex)

**E_{ρ_x}[||∇_x h̄_i||²/Var_s(h_i|x)]≤E_s||s_x−E[s_x|x]||²≤C R²**, 

ratio taken zero where variance zero. This is actual normalized conditional pair slope bound, using recovered per-coordinate stationary score L², not hidden density inverse. For arbitrary full movie conditional h use actual path posterior instead; this state-score gradient identity does not automatically extend to five-frame conditioning.

At fixed R prior true quartic log-density tail and polynomial score/Hess bounds justify dominated differentiation twice of marginal ∫ρ_s(x,y)dy and numerator ∫h_i(y)ρ_s(x,y)dy over each compact visible x set. Marginal positive smooth, so h̄_i C²; true mixture parity under x→−x makes it even (h quadratic), and translation at x=0 forces zero nonzero-charge mean. Thus h̄_i(x)=O_R(|x|²), ∇h̄_i=O_R(|x|) near origin. For weighted angular f_Q, ∇f_Q=O(|x|^-1), so conditional ordinary pair contraction h̄·∇f_Q=O_R(|x|), no near-zero singular there. h̄ times second derivative O_R(1), third derivative O_R(|x|^-1), locally L² in six dimensions. These fixed-R regularity gains apply only to pieces whose other factors depend solely on visible x (e.g. constant r or K times h·q in prior kinetic composite correction); actual joint hidden drift times h cannot replace by conditional mean product. Constants not R-uniform. The normalized slope upper O(R²) and actual pair amplitude O(R) do not pay physical relative hidden correction in lower p_B.

Thus actual stationary structure yields a real finite-power radial coexistence lower and precise hidden pair conditional regularity/slope, but not the fixed fraction or signed conditional cancellation needed for p_B and Jp. No new integrations or Gate D claim.
