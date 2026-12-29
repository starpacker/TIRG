# Constructive exact original Gaussian detector fee for the mass-free B angular source

Continuation of true B p_B lower criterion and conserved weighted radius Q=S_e+S_b+5S_c. This provides an explicit valid actual detector test for approximating the rational angular visible source G_Q=A_Q Z/Q^(3/2), without reconstructing hidden modes or changing the physical detector. It does not estimate the unknown true angular moments or hidden correction.

Use the six noise-free real B coordinates x (undo the known invertible gains), detector y=x+N, N∼N(0,Σ), independent given x. Q=xᵀ A x, A diagonal positive (w_i/2 repeated in quadratures); actual independent Gaussian detector Σ diagonal in these coordinates, or simultaneously whiten/diagonalize positive quadratic. T_B v(x)=E[v(y)|x], ||T_B*d||₂≤p_B.

## 1. Exact detector inverse for polynomial times a broad Gaussian
For t≥0 with I−2t Σ A≻0, let D_t=I−2t Σ A, B_t=t A D_t^−1. In coordinates with diagonal A,Σ, define
 v_{t,ℓ}(y)=det(D_t)^−1/2 exp(−yᵀB_t y+ℓᵀD_t^−1 y−½ ℓᵀΣ D_t^−1 ℓ).
Direct completing squares in Gaussian convolution gives
 **T_B v_{t,ℓ}(x)=exp(−tQ(x)+ℓ·x).**
For any polynomial P, define v_{t,P}=P(∂_ℓ) v_{t,ℓ}|_{ℓ=0}; then T_B v_{t,P}=P(x)e^(−tQ). For t=0 these are ordinary Gaussian deconvolution Hermites; at t>0 they are polynomial times decaying Gaussian. On compact t∈[0,T] strictly below t_max=1/(2λmax(Σ^{1/2}AΣ^{1/2})), coefficients are explicit bounded functions of physical detector scales; actual finite-R moments give finite detector L² norms. No Gaussian law of x assumed.

## 2. Fractional angular denominator: exact truncated inverse and priced near-zero residual
For a>0,
  Q^−a=Γ(a)^−1∫₀^∞ t^{a−1} e^(−tQ) dt.
Every term in actual G_Q is a finite polynomial numerator over a positive half-integer power of Q (including kinetic, diffusion, and pure selected quartic). For one term P/Q^a define the detector test
  **v_{T,P,a}=Γ(a)^−1∫₀^T t^{a−1} v_{t,P} dt, T<t_max.**
Then actual detector image exactly P Q^−a γ(a,TQ)/Γ(a) where γ is lower incomplete gamma. The remaining fee is exactly
  **||P Q^−a Γ(a,TQ)/Γ(a)||_{L²(ρ_s)},**
upper incomplete Γ. Can pay by splitting Q≤q0 and Q>q0, using true actual visible negative moments and monotonic tail Γ(a,Tq0)/Γ(a); no assertion a matched fixed detector makes TQ large. The strongest angular singular term behaves like O(1/Q); six real coordinates make its squared norm locally integrable at fixed R (p<3), but uniform R inverse moments are unproved. The detector norm is bounded by Minkowski, ∫₀^T t^{a−1}||v_{t,P}||₂/Γ(a), with actual y distribution (not reference Gaussian). Combine finitely many terms using their real signs before estimating residual. One can optimize T or retain independent polynomial Hermite corrections under the same exact detector; no changing observed data or acceptance.

## 3. Actual lower certificate and scope
For any such combined test v, the prior exact angular Ward gives
 p_B ||v||≥ |g E_s visible direct(β∇ f_Q)|
              −|g E_s R_act,Q+E_s[d R_H,Q]|−||d|| ||G_Q−T_B v||₂.
A simple sufficient positive *direct* source condition is weighted w=√U/(1+4r_c)^(3/2) and E_w[r_c(1−r_c)]>1/12, since m_Q(c)=2c(1−c)−(1−2c)_+²/4≥3c(1−c)−1/4. Actual mean fraction and variance determine E_w[c(1−c)]; no phase distribution assumption. Positive direct source still must exceed true signed hidden correction and inverse residual for a p_B lower. Qualitative p_B>0 for R3–6 was already archived and is not new proof of critical scale.

This report operationalizes the observation inverse part of the actual nondegeneracy proof; it is not itself a numerical lower and no finite-power p_B or full gate claim. No new data or instrument change. 
