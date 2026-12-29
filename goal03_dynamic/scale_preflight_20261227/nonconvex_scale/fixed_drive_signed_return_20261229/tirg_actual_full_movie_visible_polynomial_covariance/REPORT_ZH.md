# Complete common movie cut: rank-free visible polynomial part of remaining conditional covariance has a real p_B J_B bound

This combines collaborator TIRG_Phase03_hidden_return.md (actual real B cut frame Z, exact Pε=Vε+Cε+Dε and ||V_o||_var≤2p_B J_B) with the true augmented-cut source decomposition in companion proof. Aim is to pay **a further piece of C_o+D_o**, not to pretend V_o is all information. Actual common five-frame tests, original h=.004, no new measurements. Use total variation of signed measures (L¹ density), with any bounded movie test O, not finite rank.

## 1. Time-even/odd marked state kernels and observed size
At cut latent state x with posterior sign d(x), let aσ,bσ denote true forward pre/post window prediction kernels, a0,a1 and b0,b1 their sign-even/odd averages. Actual reverse windows differ by opposite-arm forward kernel plus δ_a,δ_b sourced by real Lσ†−L_−σ=2∇ℓσ·∇. Let M_a=d a0+a1, e_a=E[s δ_a|x] and define m_a=d a0+e_a/2, n_a=a1−e_a/2; signs for the relevant playback window reversed if needed. Thus m_a=(M_a+marked reverse M_a†)/2, n_a=(M_a−marked reverse M_a†)/2; same b. These are actual sign-marked time-even/time-odd state kernels, each true bounded TV ≤1.

Under actual cut detector noise (original B frame), E[m_a|Z] and E[m_b|Z] are observed A_s,B_s, whose TV pointwise ≤E[|U_B||Z], U_B=E[s|whole B movie], ||U_B||₂=p_B. Observed E[n_a|Z],E[n_b|Z] time-odd marked kernel TV≤E[|W_B||Z], W_B=E[sε|whole B], ||W_B||₂≤J_B. A single forward marked M_a alone is bounded in observed size only by p_B+J_B, not p_B.

The actual no-δ residual of C+D at a cut, in covariance tensor notation, is Cov_z(d a0,b1)−Cov_z(a1,d b0). Replace d a0=M_a−a1 and d b0=M_b−b1: hidden Cov(a1,b1) cancels. Then rewrite in modified m,n:
  **Cov_z(M_a,b1)−Cov_z(a1,M_b)
    =Cov_z(m_a,n_b)−Cov_z(n_a,m_b)+½[Cov_z(M_a,e_b)−Cov_z(e_a,M_b)].**
Exact by bilinearity; order matters for tensor factors (each first factor pre, second post). Last two true mismatch covariances and outer Q_z δ terms remain. No independent posterior product approximation.

## 2. Actual polynomial component of the time-odd state kernel
Whiten the original cut detector in its six visible real coordinates, Z=X_vis+N with N standard Gaussian independent of latent state/windows except the fixed cut reading (assign the shared cut reading to at most one segment; for that factor treat its observed value as fixed or condition separately). For fixed polynomial visible basis ψ_j(X_vis) (fixed finite degree, can use any fixed subspace), with actual latent mixture Gram G_ij=E_s ψ_iψ_j invertible, define signed measure coefficient
  c_j(dy)=Σ_i (G^−1)_ji E_s[ψ_i(X_vis) n_b(x,dy)].
Then w_b(x,dy)=Σ_j ψ_j(X_vis)c_j(dy) is exact latent L² polynomial projection; n_b−w_b is actual hidden or higher polynomial innovation, not assumed small.

Original Gaussian inverse Hermite test v_i(Z) obeys E[v_i(Z)|X_vis]=ψ_i(X_vis). For noncut predicted window coordinates with independent original detector noise, tower and actual time-odd observed bound give
  ||E_s[ψ_i n_b]||_var
    =||E[v_i(Z) E[n_b|Z]]||_var
    ≤ ||v_i||₂ J_B.
So each c_j costs actual J_B times Gram inverse/true polynomial inverse norm, not hidden latent score norm. Fixed finite polynomial class, actual normalized cut moments subpower and Gram inverse subpower would make all c_j ≤J_B R^{o(1)}. These low-moment and Gram conditions require independent physical proof; no generic uniform claim.

## 3. Vector-measure Gaussian derivative bound in TV, with no rank assumption
For pre-window even marked state kernel m_a(x,dx_pre), set M_a(z,dx_pre)=m_Z(z) E[m_a(x,dx_pre)|Z=z]. As signed joint measure in z and window coordinates, ||M_a||_var≤E|U_B|≤p_B. It is Gaussian convolution in the actual cut variable z of a latent signed mark whose TV ≤1 (for window not duplicating cut reading; cut components fixed in tests as above). Hence for every fixed directional derivative order m, ||∂^m M_a||_var≤C_m, by derivative L¹ norm of Gaussian. This is valid for Banach signed-measure TV, not scalar rank decomposition.

A finite-difference interpolation proof: for k<m choose finitely many coefficients for the k-th directional derivative, exact on polynomials through order m−1 (Vandermonde). Translate M_a by grid step λ and use Taylor integral remainder in the TV norm:
  ||∂^k M_a||_var ≤ C_{k,m}[λ^−k ||M_a||_var+λ^{m−k}||∂^m M_a||_var].
Take λ=p_B^(1/m), or M_a=0 directly if p_B=0, yielding
  **||∂^k M_a||_var≤C_{k,m} p_B^(1−k/m).**
Mixed partials follow by polarization. No need to divide by a lower observed density. If p_B has a finite-power lower R^−C in actual family, this bound is p_B R^{o(1)} (every ε>0 by sufficiently large fixed m). For polynomial z weights, split |z|≤R^δ and complement. True derivative of Gaussian convolution has all fixed weighted TV moments controlled by actual corresponding normalized latent/noise moments (independent detector and bounded latent mark). If those are subpower, choosing large fixed moments pays complement, small δ pays central polynomial weights, giving the same p_B R^{o(1)} for finitely many weighted derivatives.

The actual marked Gaussian identity is
 m_Z(z) E[m_a ψ_j(X_vis)|Z=z]=ψ_j(z+∂_z)M_a(z),
where polynomials of z+∂ commute in whitened coordinates; no independent Gaussian state approximation. Subtract the true product m_Z E[m_a|Z] E[ψ_j|Z] to obtain the conditional marked covariance density. The product's integrated TV≤||U_B||₂ ||ψ_j(X_vis)||₂ by conditional Jensen/Cauchy. Derivative part just proved. Consequently
  **∫ ||Cov_z(m_a,ψ_j)||_var dν(z) ≤ p_B R^{o(1)}**
under the stated actual moments/finite-power assumptions, uniformly for all bounded window tests, no ranks.

## 4. New paid subpiece of the full residual
The conditional covariance tensor Cov_z(m_a,w_b)=Σ_j Cov_z(m_a,ψ_j)⊗c_j, so integrated TV ≤Σ_j ||c_j||_var∫||Cov_z(m_a,ψ_j)||_var. The symmetric other window is analogous. Therefore the exact identified time-even marked × visible polynomial projection of time-odd state innovation in C_o+D_o satisfies
  **||∫ [Cov_z(m_a,w_b)−Cov_z(w_a,m_b)]dν||_var ≤ p_B J_B R^{o(1)}.**
This is a rank-free bound for that part for any bounded full common-movie test O, not only one power pair. If the split includes cut readings in a window, use the pre/post noncut kernels and O_z with the fixed shared cut coordinates; coefficient/derivative argument applies to kernels independent of cut detector noise, and O_z bounded. Do not silently differentiate the test's fixed cut argument.

Both hidden/nonpolynomial residual n−w, all e_m and outer Qδ mismatch terms still unpaid, as is TV→relative L²/KL tail. At actual critical family the finite-power p_B lower and fixed-degree Gram/moment conditions themselves remain to be proven; finite-box R7/R8 nonzero not sufficient. This proof identifies an additional physically observed part, not full Jp domination. No new measurements, no altered gate.
