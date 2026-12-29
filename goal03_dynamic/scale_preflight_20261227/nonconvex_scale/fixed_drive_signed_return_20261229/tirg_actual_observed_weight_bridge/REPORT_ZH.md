# Exact observable positive endpoint-weight bridge: B measured posteriors unchanged, latent Doob weight includes physical readout floor

This connects positive-weight angular-area method to collaborator actual p_B,J_B projection without pretending a hidden normalizer is measured. Original common b,c noisy exposure powers after gains undone, positive independent circular Gaussian noises. Let hat S_i=|Y_i|², ν_i=E|N_i|², hat W=hat Sb+hat Sc, hat D=hat Sb−hat Sc. Both frames use same noise. Choose fixed c≥|ν_b−ν_c| (analytic regularizer not added observation). Define actual observed positive endpoint weight
  hat V=hat W+c, hat a=(hat D−(ν_b−ν_c))/hat V, |hat a|≤1
(up to null hat V=0 if c=0). For two selected actual frames t=0,h or sublag nh, M(Y)=hat V0 hat Vh is nonnegative and measurable with respect to original common movie (also full B movie). No additional noise samples. Let actual latent V=W+ν_b+ν_c+c, D=Sb−Sc.

## Exact observed angle-area equals original latent F
Given physical endpoint states, original independent detector noises imply
 E[hat V_i|X_i]=V_i, E[hat D_i−(ν_b−ν_c)|X_i]=D_i.
Therefore
 E[M(hat a0−hat ah)|physical path]=D0 Vh−V0 Dh.
Stationarity cancels the added constant in V, giving original F_bc=½ E_forward[M(hat a0−hat ah)]. Since common-leg movie invariant under drive flip in original geometry, and M time even while angle difference time odd,
  **2F_bc/Z_M = E^M[ε (hat a0−hat ah)]**,
where Z_M=E M=E V0Vh and dP^M=M(Y)dP/Z_M for actual mixed sign and playback extended law.

## 1. Measured posterior genuinely preserved under this positive tilt
Because M is a deterministic function of the actual movie Y^B, conditional law of hidden path,s,ε given Y^B is unchanged:
  **E^M[s|Y^B]=U_B, E^M[sε|Y^B]=V_B, E^M[ε|Y^B]=W_B.**
Here U_B,V_B,W_B are original measured posteriors with ||U_B||_2=p_B, ||V_B||_2≤J_B under original mixture (not under arbitrary hidden weighting). Thus in this exactly observed weighted angle test the factor product remains measured:
  2F_bc/Z_M =
  E^M[(hat a0−hat ah) U_B V_B]
  +E^M[(hat a0−hat ah) Cov(s,sε|Y^B)].
The first is bounded by 2||U_B||_{2,P^M}||V_B||_{2,P^M}. Original actual weighted high moments allow transfer without postulating state posterior p. E.g. for fixed q>1,p=q/(q−1),
 ||U_B||_{2,P^M}²≤(||M||_q/Z_M) ||U_B||_{2p}²
                 ≤(||M||_q/Z_M) p_B^(2/p)
since |U_B|≤1. Similarly V_B and J_B. Under original actual normalized moment/subpower weight ratios and finite-power lower of p_B,J_B, take q large fixed to obtain product ≤p_BJ_B R^{o(1)}. No conditioning on additional detector dimensions. The remaining joint posterior covariance is exact same physical debt, not resolved by the weighting.

## 2. Corresponding true latent Doob bridge has a strictly positive physical weight
Integrating original independent endpoint detector noises out under P^M, latent path marginal is exactly tilted by V0 Vh. Thus actual center-state Doob drift, energy and norm similarity apply to **positive V=W+ν_sum+c**, without hidden normalizer or arbitrary cutoff and without changing detector. The conditional detector noise under the tilted joint law is reweighted, not silently assumed original independent Gaussian; all exact statements above refer to the actual augmented tilted law and standard original conditional expectation before tilt. Posterior conditioned on actual Y still unchanged.

This observable choice and the Sylvester normal-form positive U serve different exact purposes. U=W+4σgZΣ removes bare active triangle from imbalance and common scalar mass in ratio drift, but is analytic hidden weight; its tilt would CHANGE Y posteriors unless accounted. Observable weight V adds a physical readout floor to D/V, so common mass in forward quotient leaves explicit floor mismatch (LD−(D/V) LV includes −μD(ν_sum+c)/V), although true skew-current form still excludes explicit passive common mass. Comparing the two weighted representations requires hidden ZΣ source/normalizer correction, not assuming their posterior norms identical.

This supplies an exact original-camera-compatible positive angular bridge and genuinely measured p_BJ_B product fee; no new finite-power lower or control of the joint hidden covariance follows. Gate D not passed, no physical acquisition.

## Detector-floor obstruction (why this tradeoff is real)
No nontrivial nonnegative single-frame function f(Y) can have exact conditional expectation W(X) for every true visible x with nondegenerate Gaussian noise: at x=0 W=0, so E[f(N)]=0 and strict Gaussian density implies f=0 almost everywhere, contradicting nonzero x. With full support and continuity of Gaussian expectation the same holds if asserted only almost everywhere. Noise-subtracted hat W−ν_sum is unbiased but can be negative; it cannot define a uniformly positive Doob endpoint measure. The positive observed floor and hidden analytic normal form are genuinely different exact routes, not interchangeable regularizers for the same posterior.
