# Actual conditional covariance offdiagonal: charge-paired bulk cancellation and exact zero-mode surface cancellation

Original true passive M1 finite Fourier Gibbs, u_R=R/3, safe high H⊂B_R, K_x=9|x|², r_R/R² bounded and ≥−1. Same physical sharp cutoff; smooth analytic taper of high primitive only, as in tirg_actual_conditional_high_surface. No extra samples or Gaussian replacement. All low tests below are Q=p X_-q, p real fixed, q=j+k fixed nonzero low. The result isolates a new conditional covariance cancellation, not the total actual Hodge source or JJ/Jp critical conclusion.

## 1. Conditional cumulant decomposition avoids any unknown Witten score

Fix actual low L. Set M_l=X_l for low and M_l=m_l(L)=E_H X_l for high (zero outside B_R), and ξ_l=X_l−M_l for high, zero otherwise. Complex true centered covariance C_xp(L)=E_H[ξ_x barξ_p], Hermitian PSD. Expanding the cubic gives exactly for high x:

 E_H[X_x(φ²)_{q−x}] = m_x E_H[(φ²)_{q−x}]
       +2 Σ_{l∈B_R, x+l−q∈H} M_l C_{x,x+l−q}
       +Σ_{p,r∈H,p+r=q−x} E_H[ξ_x ξ_p ξ_r].

The l=q summand is the resummed positive diagonal in root's report; it is genuinely exact, not a truncation of the Witten offdiagonal. All l≠q terms are mean-field covariance couplings, plus a separate true conditional centered third cumulant. This splitting follows ordinary expansion conditional on low, and includes high conditional means. Equivalently E_H W=C for the constant-source high Witten inverse matrix W; the conditional centered third term is the part where the Witten source contains the random centered high field. Using PSD of the constant-column averaged C for that random source would be invalid.

## 2. Exact fixed-low-charge pairing, no isotropy

Let d=l−q and 
 D_x = 1_{x−j∈B_R} χ((x−j)/R)m_{x−j,j} −1_{x−k∈B_R} χ((x−k)/R)m_{x−k,k},
with high support implicit in taper χ. Symmetric H and real Fourier fields imply, pointwise in low configuration,

 C_{−x−d,−x}=E_H[barξ_{x+d} ξ_x]=C_{x,x+d}.

The involution x↦x'=−x−d preserves the domain D_l={x:x,x+d∈H}. Consequently the summed offdiagonal trace against that field coefficient is EXACTLY

 Σ_{x∈D_l} D_x C_{x,x+d} = 1/2 Σ_{x∈D_l}(D_x+D_{−x−d}) C_{x,x+d}.

This is stronger for a fixed l than unpaired Witten norm. On common retained taper interior, D_x = h_R(x) + O(R^-2), with h_R odd, O(R^-1), derivative O(R^-2) (first Taylor terms of m_j and cutoff taper). For fixed d, h_R(x)+h_R(−x−d)=O_d(R^-2). Conditional BL |C_xp|≤1/(cR²), number O(R³); therefore *paired bulk* is O(R^-1), multiplied by E|X_q M_l| after low weight. This is true even anisotropic conditional covariance and arbitrary low configurations. It does not sum uniformly over growing l; constants grow with |l−q| and mean fields of high l are not controlled.

The boundary remains on O(R²) layer. But for l=0, d=−q and x'=q−x, exact exchange x'−j=−(x−k), x'−k=−(x−j). Sharp masks and even taper swap exactly, including on the boundary. Leading common m0(x) is even, changes by O(R^-1) under x↦q−x. Thus D_x+D_x' is O(R^-1) also on outer strip. Conditional |C_xp|≤1/(cR²) gives boundary O(R^-1). Therefore complete **offdiagonal covariance contribution for the actual low zero-mode l=0 is O(R^-1 E|X_q X_0|)** before physical u_R, no isolated O(1) surface term. It holds with actual finite-R support and without rotational averaging. If 0 is not present in low projection this claim is irrelevant, not substituted by high mean. If q=0 then l=0 is diagonal, excluded here.

For l=j, d=−k: domain x,x−k∈H ensures k-mask retained, so leading outer j-mask loss gives positive coefficient (negative m0 times −loss); l=k gives opposite. These coefficients multiply actual offdiagonal covariance and X_l X_-q, which need not have either sign. Thus this geometric exchange does not establish total cancellation for other l.

## 3. PSD deficit gives explicit weighted low-row condition

True conditional Brascamp–Lieb covariance bound C≼B^-1 with B=diag(K_x+r_R), positive safe high. Set Δ=B^-1−C≽0. Then offdiag C_xp=−Δ_xp and |C_xp|≤√(Δ_xx Δ_pp). Actual conditional Rayleigh lower, already proved, gives

 Δ_xx ≤ 1/a_x −1/(a_x+(u_R/2)E_H Z), a_x=K_x+r_R.

For fixed l in L, P_l=E S_l>0, weighted Jensen as in root's radial-tail argument implies

 E S_l Δ_xx /P_l ≤ 1/a_x−1/(a_x+(u_R/2)E[S_l Z]/P_l).

Original passive tail and score P_l≳R^-2 imply E[S_l Z]/P_l≤(41+o(1))R. For both x,p=x+d in fixed-width outer strip and fixed d, R² times weighted deficit cap ≤ δ(a_R)+o(1), with a_R=9+r_R/R² and δ(a)=(41/6)/(a(a+41/6)). Consequently by Cauchy with positive S_q/S_l weights,

 E|X_q X_l C_xp| ≤ √(E S_q Δ_xx E S_l Δ_pp)
                  ≤ R^-2 (δ(a_R)+o(1))√(P_q P_l).

No independence of low variables or conditional high rows. The actual l=q diagonal outer sign from root is ≥π mabs_R P_q [|j|/(a_R+41/6)−|k|/a_R]+o(P_q). For each fixed l≠0,q, unpaired boundary sum is at most π mabs_R δ(a_R)(|j|+|k|)√(P_q P_l)+o(√P_qP_l), using exact geometry #L_j+#L_k and dropping intersection restriction; same bound valid under paired trace. Thus for a FIXED finite group of low l, if

 δ(a_R)(|j|+|k|) Σ_{l≠0,q}√(P_l/P_q) < |j|/(a_R+41/6)−|k|/a_R

with uniform positive margin, and P_0/P_q=o(R²) and fixed finite low amplitude ratios, those mean-field offdiag low contributions cannot cancel the certified diagonal surface. Zero-mode residual is O(R^-1√(P_0/P_q)) relative. Common factor 2 from conditional covariance and p cancels in this test. This is a sufficient worst-case criterion ONLY for the finite specified low l sector, not a statement about actual ratios or growing low family. Nothing in current true moments proves these ratios small; no artificial assumption of independent low and high.

For general cutoff-dependent l, use actual weighted PSD row trace instead, retaining paired masks and real signed low coefficients. For high mean M_l=m_l, its power weight may be far smaller than S_l or not; conditional PSD/Jensen works with |m_l|² but neither useful magnitude nor uniform lower to divide its radial-tail remainder is known. The conditional centered high triple term cannot use PSD of C; it is the matrix-correlation part of Witten inverse with centered field. Conditional mean m_x E_H φ² likewise persists.

## 4. Explicit remaining debt

These identities establish a new cancellation: the fixed-field covariance bulk loses a further R^-1, and even its sharp boundary entirely cancels at leading order for the physically meaningful zero mode. The full low covariance source is not controlled by commutator norm alone, because outer mask terms for other l survive and conditional covariance can be anisotropic. Need signed actual low-charge cross-covariance trace on l≠0,q, high conditional mean and true third-cumulant trace, plus Q=s_J P_C high dependence if using score-weighted version. PSD only supplies the weighted deficit criterion above, not the required relative trace magnitude or a sign. No Gate D PASS, no uniform pJ conclusion, no samples/confirmation/git.
