# Actual same-sign high-pair tensor filter: adapted backward operator test and exact third-central-moment price

Original actual stationary M1, fixed physical sign σ, analytic low-history filter ℱ_s^L, true high coordinates Y and tensor Q=YYᵀ, real normalized Hilbert-Schmidt tensor pairing. No experimental observation changed. Use true sufficiently thin high shell and r_R/R²≥−1 only as proven where needed; no active conditional Gibbs. Isolate linear high tensor drift from actual low² quartic plus positive scalar reference kinetic/mass where available: −A_s Y, A_s symmetric ℱ_s^L measurable and A_s≥Λ I (Λ=cR²). For low² term A_L=(u/2) P_H M_{φ_L²}P_H≥0, added to remaining positive scalar damping if using previously specified split; all other actual drift terms retained as residual. This report concerns exact filtering algebra under such a split, not assuming pointwise scalar renormalized mass always positive outside proven mechanism.

## 1. Pathwise backward matrix contraction and a legitimate adapted substitute

Let Φ(t,s) fundamental solution for forward linear drift −A_r, s≤t. For fixed terminal real symmetric matrix M_i (ordinary Fourier charge h_i=Tr M_i Q, op norm O(1)), pathwise backward test
 Mtilde_s=Φ(t,s)ᵀ M_i Φ(t,s),
 solves ∂_s Mtilde_s=A_s Mtilde_s+Mtilde_s A_s, terminal M_i and ||Mtilde_s||op≤exp(−2Λ(t−s))||M_i||op. But Mtilde_s depends on *future* low trajectory, so not an adapted test in same-sign low-history filter. In particular applying Ito and declaring its stochastic term expectation0 is invalid.

Adapted substitute M_s=E[Mtilde_s|ℱ_s^L]. Because Mtilde has finite variation, optional projection yields, on fixed finite interval with usual integrability and innovation martingale representation,
 **dM_s=(A_s M_s+M_s A_s)ds+Σ_j Z_s^j dI_j, M_t=M_i.**
This BSDE identity follows by projecting the integral increments and A_s measurable; localize unbounded A_s with true finite polynomial moments. M remains real symmetric and conditional Jensen gives same pointwise operator bound. No claim of uniform martingale derivative estimates. If initial filtration has arbitrary past, innovation representation on subsequent interval; initial measurable variable harmless. May equivalently keep general continuous martingale innovation bracket if representation not yet established; same extra covariation terms then must be retained.

## 2. Exact covariance tensor and cancellation of huge linear low² drift

Let C_s=π_s[δQ⊗δQ], δQ=Q−π Q (conditional covariance operator on symmetric tensors). Write 𝒜_s Q=−A_s Q−Q A_s. True conditional covariance Ito from Kushner–Stratonovich:
 dC = [𝒜 C+C𝒜*+2 π Γ_H(Q,Q)+Cov_π(Q,R)+Cov_π(R,Q)−(1/2)Σ_j G_j⊗G_j]ds + Σ_j C^j dI_j,
where R actual residual tensor generator (all remaining nonlinear/coupled forces; constant diffusion trace covariance cancels), G_j=Cov_π(Q,b_{L,j}), C^j=(1/√2)Cov_π(δQ⊗δQ,b_{L,j}). Here Γ_H(Q,Q) tensor of gradient Gram, and covariance orientations understood as maps. This is the actual same-sign low-history posterior, not clamped law.

Now apply Ito to V_s=〈M_s,C_s M_s〉=Var_{π_s}(M_s:Q), with adapted stochastic M. Its deterministic A drift cancels exactly 𝒜C+C𝒜* since dM drift=−𝒜* M. True expected derivative:

 d/ds E V_s =2 E Γ_H(M_s:Q)+2 E Cov_π(M_s:Q,M_s:R)−(1/2)EΣ_j (M_s:G_j)²
    **+Σ_j E〈Z_j,C_s Z_j〉+√2 Σ_j E Cov_π[(Z_j:δQ)(M_s:δQ),b_{L,j}].**

No anticipation: all matrix test processes adapted. Last two terms are additional Ito variance and cross-innovation covariation, mandatory due to test depending on low history. First nonnegative, second true third central moment of hidden tensor directions and actual low drift; neither removed by scalar shell contraction nor same as negative gain square. Conditional Cauchy can bound their sum by a constant times Σ Var_π(Z_j:Q)+Σ Eπ[(M_s:δQ)²(b_{L,j}−π b_{L,j})²], but those are actual weighted physical quantities needing independent control.

## 3. What is now rigorously paid, and precise remaining obstacle

Because M_s has operator decay, h_M=Yᵀ M_s Y at fixed low path obeys Γ_H(h_M)=4||M_s Y||²≤4 exp(−4Λ(t−s))||M_i||op²||Y||². Actual stationary E||Y||²≤CR, so ∫_{−∞}^t E Γ_H(h_M) ds≤C R/Λ=O(R^-1). Boundary variance at an earlier cutoff s0 is ≤C e^-4Λ(t−s0) E||Y||⁴, hence vanishes as s0→−∞ at fixed R. This gives desired direct noise scale for fixed charge without Frobenius mode count and exactly removes selected linear tensor drift, provided adaptation and actual nonlinear source paid. No illegal future low dependence.

A direct BSDE Frobenius energy only yields E∫Σ||Z_j||F² ds≤||M_i||F², since 2〈M,A M+M A〉≥4Λ||M||F². For fixed Fourier multiplication matrix ||M_i||F²=O(m_H), not dimension-free. Not enough to price joint hidden conditional variance or third central moment with actual low drift. Actual A_s depends on wide low field, no proved slow variation on R^-2 or small off-diagonal mode mixing; Z cannot be assumed zero. If A_s deterministic, Z=0 and the desired direct O(R^-1) payment works; scalar mass A_s=a_s I instead uses fixed M_i directly with pointwise scalar covariance damping, exactly the already paid zero-charge mechanism, no adaptive cost. For general nonconstant low-charge A_L, actual adaptation fees plus nonlinear R remain precise sufficient debt to get Var_π(h_i)=O(R^-1). Even that would not pay between-low-history mean covariance for original noisy B cut. No full p_BJ_B or Gate D claim, no physical data.
