# Certified central observed-passive density lower bound: toward the camera KL upper

Original fixed R3 passive continuous model, camera A and actual independent detector noise. Auxiliary OU q=K+2.974 only as reference. No finite active/scale KL upper claimed. This addresses the conditional denominator needed for an **upper**, rather than merely another lower witness.

## 1. Jensen lower using exact conditional Gaussian log path density

Earlier report PASSIVE_PATH_COMPARISON_AND_PICARD proved full passive stationary path ratio R=e^J/Z, J=(H0+HT)/2+∫W dt, H=α||X||²/2−∫F⁴/24, α=m−1, W=−LγH/2−||C||²/4, C=∇H. Let c be actual camera noisy movie and γ_C its auxiliary proper complex Gaussian law. Passive observed density ratio
    p_μ(c)/p_γ(c)=Eγ[R|C=c]≥Z^-1 exp(Eγ[J|C=c]).
This is exact Jensen, not approximating true posterior by Gaussian. Gaussian conditional field at any time has mean M only on six retained observed real Fourier directions, proper diagonal covariance (for each conjugate mode pair same variance v_k), all unobserved variances unchanged 1/q. Gaussian conditional means/covariances computed from 5×5 covariance of each camera mode. For each t let V=Σv_k, Vq=Σq_k v_k, s=||M||², α'=α−V/2 and qnorm=⟨M,qM⟩, A4=∫M⁴. Then
    EH=α V/2−V²/8 + (α'/2)s−A4/24;
    E LγH=αN−N(s+V)/2−E⟨qX,C⟩;
    E⟨qX,C⟩=α'(qnorm+Vq)−(Vq/2)s−∫(qM)M³/6.
For E||C||² use conditional Gaussian Wick degrees:
    rank0=||α'M−ΠM³/6||²;
    rank1=∑_(k,p) v_p |α'δ_kp−0.5(M²)_(k−p)|²;
    rank2=0.5∑_(k,p,q) v_p v_q |M_(k−p−q)|²;
    rank3=(1/6)∑_(p,q,r:p+q+r retained) v_p v_q v_r.
Thus conditional integrand E W is computed exactly from conditional means and covariance, and depends only on small visible directions. Floating screen on 256 auxiliary observed draws: m=2.974 log ratio lower median−1.043, minimum−1.107; m=1.75 median−1.126,min−2.126. Independent conditional Gaussian MC audit agrees within its sampling error. This is promising: observed denominator typical bound ~0.35, considerably better than full-path sup. But floating sample not a global lower.

## 2. Exact rational lower on central observed energy shells

Let E(c)=Σ_(three modes) c_k^* S_k^-1 c_k where S_k is proper complex five-frame covariance with actual detector. Under reference observed law E~Gamma(shape15,scale1). For each time explained conditional variance r_k≤1/q_k. By Cauchy, if E≤E0 and energy fractions p_k≥0, sum≤1, |M_k|≤sqrt(E0 p_k/q_k). For v_i range use [0,1/q_i] on camera and fixed reference variance on others, so V,Vq have rigorous simple endpoints.

Expand prior formulas with rank1 weight W_d=Σ_(p:p+d retained)v_p≤V, rank2 coefficient≤V², ∥Π M³∥²≤∫M⁶. Integration by parts ∫(qM)M³=m A4+3∫M²|∇M|² gives lower
    EW≥W0_min + s_coeff·s + (α'_min/2) qnorm
           −(1/12+5V_hi/48) A4 −∫M²|∇M|²/4−∫M⁶/144,
    s_coeff=N/4−Vq_hi/4−max(α'²)/4+min(α'V)/4−V_hi²/8.
Use corners for extrema of α' and V, positive Wick rank3 covariance sum exact rational at variance upper, W0_min the resulting zero-mean lower. EH lower uses V endpoints and α'_min. Drop positive s/qnorm coefficients, bound negative terms by upper magnitudes. For each simplex cell p1,p2 lower edges in 1/40 grid, p3≤1−p1_lower−p2_lower; use componentwise exact rational sqrt-up of amplitude maxima. Expand Fourier M²,M³ with absolute coefficients (all phases safely aligned) to upper A4, ∫M⁶, and ∫M²|∇M|²=(1/4)∫|∇M²|². This is a true bound uniform in t and in the entire 30-real-dimensional energy shell, no time quadrature. Exact rational normalizer upper from radial quartic tangent s0=3.71 and Gaussian determinant. All sqrt and exp outward rational; exact gamma shape15 tail bounds. 

Certified lower pμ/pγ for any observed movie with E≤:
| E | lower ratio | reference tail Pγ(E>E0) |
|---:|---:|---:|
|15|0.135186177262067|0.465654|
|20|0.077689577320165|0.104865|
|30|0.015951766715236|9.206824e−4|
|40|0.001720062769067|1.975624e−6|
|50|9.6182735867e−5|1.856803e−9|
|60|2.754198301e−6|1.021e−12|

This is an actual **uniform central denominator lower**, not a conditional-score or physical KL upper. Tight at the median is much better than shell worst-case. Source/shot noise unchanged; reference Gaussian only for comparison. Report actual tail under physical μ separately, not reference tail. 

## 3. Route to a certified numerator norm

If P(c) is a Gaussian-observable polynomial surrogate of the true signed weak density numerator N(c)=pμ(c)s_A(c)/pγ(c), then on shell a<E≤b:
    ∫ N² pγ²/pμ ≤ m(b)^-1 ∫ N² pγ,
where m(b) is the lower above. Exact Gaussian polynomial shell moments can be computed without Monte Carlo: standardize whitened observed vector y of 30 real components, E=||y||²/2. For homogeneous polynomial pieces P_d,P_e,
    Eγ[P_d P_e 1_(a<E≤b)] = Eγ[P_d P_e] Pr(Gamma(15+(d+e)/2)∈(a,b]).
For even degrees use exact integer shape gamma CDF (odd cross vanish). Angular terms may be signed; preserve all. This avoids globally applying the worst inverse denominator to the central norm. Need separately price N−P and rare physical camera tail; not valid to simply use earlier Gaussian reference score as true physical numerator. Next construct passive-posterior polynomial numerator using exact path density and physical h/ell, perhaps exploit already certified path/gradient bounds. This is a genuinely new upper-certificate tool, but not the solution by itself.

## 4. Mixed active/passive conditional reference response (negative)

Auxiliary mixed C/B OU Wick operator from previous pending process finished; 1,743,162 words (degree≤7), zero/B/C checks against independent lower-order polynomial within2.17e−19. On seed640 n32 passive fields mixed RMS1.152e−5. Replayed earlier physical paired first-active derivative difference seed631 fine uncorrected RMS5.556e−6, analytic mixed term RMS4.776e−6, subtraction worsens RMS6.870e−6. Keep negative; do not enlarge this expensive mixed correction. Actual physical conditional u_B error remains unpriced; second Picard deterministic envelope is preferred. Complete code and result archived, no new physical simulations. 
