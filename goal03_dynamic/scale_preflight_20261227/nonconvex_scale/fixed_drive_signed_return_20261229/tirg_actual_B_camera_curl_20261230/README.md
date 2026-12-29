# Actual original B-camera latent curl: signed conditional-current defect, with finite-drive numerical threshold
2026-12-30 Shanghai. Original R3 engineering continuous active steady state r=u=1, g=.02; no new samples, no confirmation, no new sensor. This is an exact marginal identity using the original full stationary law and its existing static certificates, not a weak-drive expansion. It does not resolve the original h=.004 finite-drive remainder.

## 1. Exact cancellation of conservative conditional-score terms
Use real orthonormal engineering Fourier coordinates X and diffusion 1, b=−∇U+9g Π|∇X|². Full probability velocity v=b−∇logρ. For latent visible camera coordinates Y=(X_i: i∈camera), let p the actual smooth marginal density, overbar denote conditioning on Y, f_m=−∇_Y log p. Direct marginal score integration gives
 v̄= b̄−∇_Y log p.
In particular stationary marginal velocity is divergence-free relative to p. For i,j visible coordinates, differentiating a true conditional mean yields
 ∂i b̄_j=E[∂i b_j|Y]+Cov(b_j, ∂i log ρ_hidden|Y).
The true hidden conditional score is ∂i log ρ_hidden=b_i−v_i−E[b_i−v_i|Y]. Substituting and subtracting the two equations, the symmetric Cov(b_i,b_j) cancels exactly. Conservative forces have zero direct ordinary curl. Thus
 **∂i v̄_j−∂j v̄_i = E[∂i b_j−∂j b_i|Y] + Cov(b_i,v_j|Y)−Cov(b_j,v_i|Y).**
This is an actual finite-drive conditional curl identity. All conservative score terms drop from the explicit correction; only the genuine conditional *current/force covariance* remains. It is not valid to put the conditional covariance to zero because p has a stationary density or because Gaussian reference hidden modes decouple. With physical diffusion D₀ the latter covariance is divided by D₀.

## 2. Original B geometry supplies a direct signed term
Choose the real cosine coordinates i=a=(1,0,0), j=b=(−1,−1,0), c=a−b=(2,1,0), all present in original B. The product e_i e_j=cos((a+b)·r)+cos(c·r). For the gradient-square drift, direct integration by parts gives
 ∂i b_j−∂j b_i=18g(|a|²−|b|²)∫X e_i e_j
 =−.18√2 (X_c+X_d), d=a+b=(0,−1,0).
Here X_c and X_d are real orthonormal cosine coordinates. Although d is hidden, for the bounded visible test φ=sign(X_c), E[φ X_d]=0 exactly: continuous translation symmetry permits a translation leaving c phase fixed and shifting d by π, since c and d nonparallel. The actual law is translation invariant; no independence assumption. Consequently the direct weighted curl has exact negative sign:
 E[φ(∂i b_j−∂j b_i)]=−D_B,  D_B=.18√2 E|X_c|.
For A, c=a−b is NOT in the original camera; do not substitute this test there.

Define the actual signed conditional correction
 Q_B=E[φ(Cov(b_i,v_j|Y)−Cov(b_j,v_i|Y))].
Then E[φ (∂i v̄_j−∂j v̄_i)]=−D_B+Q_B. No weak-drive response or Gaussian comparison enters the identity.

A convenient marginal-solenoidal tester is T_i=φ ∂j log p, T_j=−φ ∂i log p, other coordinates zero. This is divergence-free in p-weighted space because φ depends only on c and mixed derivatives commute. Use smooth bounded approximations to sign in c, keeping its i,j derivatives zero, then pass by L² dominated convergence. By integration by parts with original confining tails,
 E[T·v̄]=−D_B+Q_B,
 |−D_B+Q_B|≤||T||₂ ||(v̄_i,v̄_j)||₂.
Furthermore ||T||₂² ≤I_{m,i}+I_{m,j}≤I_i+I_j. This tests the actual *marginal* current, which was the missing step after the microscopic full-state theorem. If v̄=0, necessarily Q_B=D_B>0. The sign is essential: a negative defect strengthens the signal.

## 3. Quantitative finite R3 lower and finite threshold from archived actual moments
Inherit only the existing true original zero-field R3 stationary comparison as in the earlier B06 report e22a62e31b663f295997043d7f5ea0a983f33736:
 full noncentral Gaussian comparator has engineering mean b=.824 in zero leg and q_k=9|k|²+2.974, with true density ratio L² distance ≤.4251917227372341. The actual first/second/fifth shell certificate at 46221536079d8480b8a2caffe4cb3ac46631bff7 gives real connected engineering variance S_c≥.02005082 for |c|²=5. For complex conjugate normalization, each orthonormal real quadrature variance equals E|X_c^complex|² by translation phase invariance. The same true comparison gives
 E X_c⁴ ≤ v_γ²(3+σ√96)<.00312, v_γ=(45+2.974)^−1.
This is Cauchy density transfer of the Gaussian fourth/fourth-square moments (105−9=96), not a Gaussian assumption for the true X_c. Hölder interpolation gives E|X_c|≥(E X_c²)^(3/2)/(E X_c⁴)^(1/2)>.0508. Thus **D_B>.01293** in engineering units, at actual nonzero .02.

For the tester's norm, use original B06 direction Fisher upper (082b81ba566886b5daee9e1b5816a83697e78449, FEEDBACK_ZH.md). Under physical normalization ψ=X/√3, h_i=1,h_j=2, E G≤.492, Λ≤.358 inherited, a_phys²=.0972; Y_field=E∫(ψ²−z)²≤E∫ψ⁴<12.47. Last bound follows from γ point mean <.476, variance <1.1 (finite lattice exactly summed), Gaussian fourth moment ≤5.176739 and eighth moment <17.142², then L² density transfer and Jensen. Direction formula
 I_i^{phys}/V≤[h+Λ+√((h+Λ)²+Y_field/36+4 a_phys² h G/9)]/2
 yields c(1)<1.423,c(2)<2.4. I_eng=I_phys/R=9 c(h) at R3, so **||T||₂<6**. All displayed strict roundings checked by rational integer replay check.mjs.

Hence an actual fixed-drive, original B-camera dichotomy:
 **either Q_B>.00646, or E[(v̄_i)²+(v̄_j)²]>1.16×10⁻⁶.**
Indeed if Q_B≤.00646, direct-minus-correction >.00647 and use ||T||₂<6. A vanishing B latent marginal current would demand the larger exact cancellation Q_B=D_B>.01293, a concrete signed hidden debt. This result does NOT estimate Q_B from those static moments, and cannot decide which branch holds until an actual conditional-current certificate is delivered. Its advantage is that it reduces the issue to one specific signed finite-drive quantity with a verified numerical threshold; no weak-drive Taylor fee needs to be paid for the direct term itself.

## 4. Relation to the original Gaussian noisy detector, pending time propagation
If the second branch (or any nonzero latent marginal velocity) is established, the *infinitesimal* noisy two-frame arrow cannot vanish for all tests. To see it, let j=p v̄. Its nonzero finite signed vector measure has some nonzero Fourier coefficient J(ω). Select a real vector η with η·J(ω)≠0 and ξ=ω−η. For two independent Gaussian noisy readings at times 0,t, Fourier test expectations have exactly the factors exp[−ξ^TΣξ/2], exp[−η^TΣη/2] (nonzero for finite original noise). Stationarity and the true generator antisymmetry give derivative at 0 of
 E[e^{iξ·Y_0}e^{iη·Y_t}−e^{iη·Y_0}e^{iξ·Y_t}]
 equal to 2i η·J(ω) times the noise factors, in the original latent coordinate scale (up to choice of Fourier sign). At least one real or imaginary component is nonzero. This is an existence statement, not a prescribed new detector. Fixed h=.004 and the original finite five-frame KL need real time propagation and can still cancel; agent3's weak-drive proof and finite-drive remainder remain distinct. 

## Handoff
Pay the actual Q_B signed covariance (not just a Gaussian comparison, a hidden unweighted norm, or a static weak slope) with the original R3 active stationary source. If Q_B upper <.01293, strict nonzero latent B current follows; if ≤.00646, the displayed quantitative lower follows. The conditional debt must include all hidden labels and original camera geometry. No additional observations are authorized. Gate D OPEN.
