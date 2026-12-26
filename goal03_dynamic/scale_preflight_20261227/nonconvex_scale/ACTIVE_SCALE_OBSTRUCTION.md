# Active matched-scale preflight: finite drive, induced uniform field, and nonconvex ergodicity

Original reference active 123-mode box has rigorous ξ/L∈[.24676,.31267] from prior checkpoint. We use the declared fixed-physical-cutoff/volume-normalization prospective geometry, with actual active drift at h_uniform=0 (no new counterterm). Every new active trajectory is development-only finite-burn exponential Euler, not a stationary or continuum certificate. No confirmation accessed, no camera KL, critical slope or Gate D.

## 1. Active ξ and time preflight

The original R=3 original drift at r=1, four chains, normalized h_step=.006, burn4, sample8, gives ξ/L=.26263 (consistent with rigorous interval), first-shell e-fold .08126 and zero-mode .40059. At R=4 (257 modes, κ=4/3, u'=4/3, g'=.02/√κ), same time step/burn/sample, bare rescaled r'=-2.5,-1.5,-.5,+.5 gives ξ/L .20268,.21423,.21297,.20256, first-shell e-fold .07199,.07501,.07480,.07221. No matched ξ found in this short scan. There is NO critical dynamic z inference from unmatched lengths; e-fold raw time is dimensionless, physical time multiplies κ².

Independent widened scan h_step=.004, burn6, sample10 with two positive and two negative initial well centers in each parameter group. r'=-6,-4,-2.5,-1.5,-.5,+1.5: ξ/L=.96293,.19744,.23147,.24384,.24025,.21244. The apparently large -6 result is contaminated by a late interwell transition: three chain means4.4783,4.5073,4.5108 around positive well with within variance .098–.136, fourth chain mean3.1264 within variance7.1135. This cannot be a stationary critical signal. The other four-chain means agree much better. At -1.5 the short refined scan is close to the original strict lower edge .24676; sampling/step uncertainty still prevents any assertion of impossibility. Exact physical mean balance residual ~.25 in most .004 runs warns about dev discretization/burn/statistics. Report independent dynamic first-shell times and zero-mode times, not fitted z.

## 2. Induced uniform field: a structural analytic Hartree diagnostic and exact mean identity

For actual stationary field write X=b+η (b=E X0), V=E||η||² and connected third T3=E∫η³. Mean zero-mode stationarity EXACTLY gives
    r' b + u'/6 (b³+3b V+T3) = g' Σ K_k E|X_k|² + h_uniform.
Define M=r'+u'/2 E||X||². Then
    M b−u'b³/3+u'T3/6 = g' Σ K_k E|X_k|² + h_uniform.
The right-hand active source is positive at h=0 by nondegenerate noise. There is an exact induced odd (uniform) field, not a passive Z2-symmetric mass-only problem. Whether this rounds the true critical path needs proof/model calibration. The wide scan explicitly records each term and nonzero connected T3 (do not use unjustified Gaussian closure).

In Hartree closure ONLY, put T3=0 and nonzero covariances 1/(m+K), M=m. The maximum over positive b of m b−u'b³/3 is (2/3)m^(3/2)/sqrt(u'). For h=0 a necessary Hartree branch condition
    (4/9)m³/u'≥g'² (Σ K/(m+K))²
has a unique positive threshold (monotone left/right). Exact rational bisection gives m_min for R3/4/5/6: 2.284867,3.738521,5.944748,8.784637. Original physical static ratio proxy m=9/(S0/S1−1) lies [2.33199,3.74392]. Therefore at R4 the Gaussian-Hartree branch barely reaches the upper proxy edge, R5/R6 cannot match it in that closure. Actual nonzero T3 and non-Hartree covariance matter; this is NOT a theorem of no physical scale.

At target original proxy m=2.974, active RHS R3/4/5/6=2.26555,4.22226,7.70866,12.77296 while branch maxima3.41917,2.96108,2.64847,2.41772. Under fixed physical UV the normalized induced source grows with cutoff, while *bare* approximate zero-mean cancellation field −.02 κ^-3 Σ K/(m+K) ≈−2.27,−2.06,−2.15,−2.26, approaching an order-one physical counterterm. To obtain a true critical manifold it may be necessary to tune the relevant conjugate field as well as mass, rather than assert original h=0 is critical. Any such new field is a PHYSICAL protocol change and has NOT been applied; discuss with user before using it as acceptance. The original h=0 finite-box I_A<I_B proof unchanged.

## 3. Genuine nonconvex invariant existence independent of global contraction

For any retained R and real field, normalize spatial integral. Exact integration by parts gives active radial term g'∫X|∇X|²=(g'/2)〈X²,KX〉. By Kmax=9R² and Young,
    〈X,B(X)〉 ≤ −r'||X||²−(1/2)〈X,KX〉−c ||X||⁴,
    c=u'/6−g'² Kmax/8>0
with declared physical scaling u'=κ,g'²=.0004/κ. At R4 c=.21682222 exactly. This does NOT require positive mass or weighted Bernstein constants. For a=max(0,−r') and V=||X||², LV≤2N+2aV−2cV²≤−V+[2N+(2a+1)²/(8c)]. Smooth locally Lipschitz coefficients and this global Lyapunov ensure nonexplosion and tight time-average distributions; additive nondegenerate Gaussian noise gives strong Feller and irreducible, compact positive transition density, hence unique invariant. Standard finite-dimensional Harris Lyapunov+small-set theorem gives qualitative exponential convergence in weighted TV (no useful numerical rate here). Stationary moments: using L V^p and Hölder, ||X||_{2(p+1)}≤sqrt((a+sqrt(a²+4c(N+2(p−1))))/(2c)). Also exp(λ V²), λ=c/8, generator drift polynomial (4N+8)V+4aV²−4(c−4λ)V³, eventually negative; explicit thresholds archived. This is an exact genuine mathematical guarantee for negative mass field, not precise burn or MLMC bound. In contrast, DB(0) positive for negative mass uniform directions, so former global contraction impossible.

Attempted extension of weighted Bernstein rational SOS to univariate degree4 with C²64,72,80 (positive-margin and smaller-margin Douglas–Rachford searches) failed to produce a verified Gram within budgets. This is numerical certificate search failure, NOT evidence inequality false. Preserve logs and use radial theorem instead; do not use a negative/approximate eigenvalue as certificate.

Next: actual independent active ξ/τ calibration and meaningful nonconvex mixing bound needed before matching physical scales. Important potential critical-manifold counterterm must be discussed; do not move the goalposts or alter bare source secretly. Continue original physical camera-bound problem; no Gate D.

Independent finer active-development panel at r'=-1.75,-1.25 (h=.002, burn6, sample8, four mixed-start chains) obtains ξ/L=.244748,.246328, first-shell e-fold .078079,.078597. Four chain zero means are closely aligned in each arm; mean balance residual now about −.092/−.091 vs previous +.25, consistent with substantial dev uncertainty. The latter ξ estimate is just below the original strict interval's lower .246762, so **κ=4/3 cannot be excluded** and is worth certified active calibration near r'=-1.25. It is incorrect to claim a no-go for actual active matching from Hartree. However the severe metastability artifact at more negative mass and Hartree field-source growth make larger critical scales qualitatively different. No change of uniform source performed.
