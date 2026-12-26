# Certified original centered sign overlap: projected density screen and much sharper comparison partition

Original 123-mode continuous active stationary model at |g|=.02. As in FINITE_DRIVE_CENTERED_CLOCK.md, translate the hidden zero mode by sign×.824. Both centered sign laws have the same nonzero-mode camera; sign reversal is T and the Gaussian comparison γ is centered and T invariant. All results concern sign distinguishability and the sign posterior, not the time arrow of camera A/B or any scale slope.

## 1. Parity-projected original density constraints (negative screen)

Let r=dμ_+^c/dγ, r^T=dμ_-^c/dγ; e=r−g for the established degree-four normalized trial g (here g denotes the density trial, not drive). A translation invariant Wick word of degree n transforms under T=−half translation by (-1)^n, so P_o selects odd degree and P_e even degree; remove the constant of g and r. Use the exact earlier mass form
    d||e||² + k⟨e,D'_α e⟩≤⟨e,R⟩, B*e=−B*g.
For W=u P_o+v P_e, 0≤u,v≤1 on nonconstant subspace, replace d||e||² by d||e||²_W and polarize:
    ||r−1||²_W ≤ ||g−1||²_W + C(R+2dW(g−1))/(4kd).
The constrained inverse C uses the same actual 7959-column band, affine offset B*g unchanged. Only the low source differs; high residual bins are unchanged. The exact low direct part is quadratic in u,v, and inverse RHS affine. Enumerate zero/odd/even/total corners, use nonnegative bilinear interpolation for RHS intervals and exact inverse proposal vectors (quadratic Gram), maintain original integer matrix and certified floor.

All source/matrix replays verified; exact corner direct sums match polynomial, band hash and exact integer action checked. Odd variance upper .153366; even centered .158686; total .180788 (unchanged); trial error .148653. These bounds are too conservative to give a small sign posterior by this route.

There is a sharp pointwise algebraic bound valid without denominator cutoff. For m≥|a|, any A>1,
    a²/m ≤ A a² + (m−1)²/[4(A−1)].
For m≥1/A trivial; for smaller m maximize (m−Am²)/(1−m)² at m=1/(2A−1). Apply m=(r+r^T)/2 and a=(r−r^T)/2. The mixed projected-mass certificate gives J_static=γ a²/m≤.216870 (A=1.24), versus .218754 from total radius alone. No significant improvement; keep the failure.

## 2. Same true μ, positive strongly-convex comparison ν3

The previously verified stationary entropy D(μ||ν3)≤.000122430, ν3 defined by density_stationary_lsi and density_steady_chi, is valid for the original physical active steady state, not a startup. Transform ν3 by the same hidden shift and T to compare both signs. In centered Gaussian coordinates write its log weight (unnormalized) F_+=H−φ=F_e+F_o, F_−=T F_+=F_e−F_o. The prior comparison normalization is Z_+≤1.028258800444136230504; Z_+=Z_−, and actual normalized ν3 has Gaussian density second moment≤1.156698114261. H is the previous centered polynomial Ψ+R3−γΨ; φ is the radial stabilization at R=3.5. The odd polynomial H_o has only Wick degrees1,3 and its exact ν3 L2 upper .244961872 (reference_odd.py). Radial odd moment can be bounded by the Gaussian MGF: if s_±²=(b±Y0)²/40+||Y_perp||², then |φ_o|≤(10.25 b/40)|Y0|(s_max−R)_+ by the exact derivative with respect to s²; use |Y0|≤√40 s_max+b and both Gaussian tails. This direct odd-potential bound already gives true sign posterior J≤.071341.

But a stronger result uses the **even partition** Z_e=γ e^{F_e}. Hellinger squared of ν+ and ν− equals 2(1−Z_e/Z_+). We lower bound Z_e without any new numerical physical sampling.

The even polynomial H_e=Q−W4/24 where Q=Σ a_k :Y_k Y_-k:, a_k=(e1+P(k;(k)))/2, and W4=∫:Y(x)^4:dx. Write C(r)=Σ q_k^-1 e^{ik·r}, D(r)=Σ a_k q_k^-2 e^{ik·r}, C2=Fourier(C²), DC=Fourier(D C), full convolution momentum not cut. Exact Gaussian Wick pairing yields
    γQ²=2Σ(a_k/q_k)²,  γW4²=24Σ_p C2_p²,  γQW4=0,
    γQ³=8Σ(a_k/q_k)^3,
    γQ²W4=24(Σ a_k/q_k²)^2,
    γQW4²=192Σ_p C2_p DC_p,
    γW4³=1728Σ_p C2_p³.
An independent full original orbit enumeration agrees exactly on the second moments; direct rational Wick matching on a small real Fourier field verifies all four triple-pairing factors. These identities include all cutoff and multiplicities; no asymptotic truncation.

Since e^x≥1+x+x²/2+x³/6 for every real x (positive fourth remainder), set x=H_e−φ_e, with φ_e=(φ(Y)+φ(TY))/2 nonnegative. Exact Gaussian centered moments give γH_e²=.0257503967130279, γH_e³≈−.007928745901616. Bound H_e L4 by hypercontractivity of the second/fourth Gaussian chaoses; bound all cross terms with φ_e via Hölder and Gaussian MGF. For φ(s)≤10.25 s(s−R)_+²/2, the p-th moment upper is (10.25/2)^p R^p M(t)e^(−tR²)[2p/(e(2tR−p/R))]^(2p), using s=R+z and (R+z)^p≤R^p e^(pz/R). Outward rational roots and exp, no estimate from Gaussian samples. Thus Z_e≥1.011553740695716, giving reference Hellinger²≤.032491936351442. The lower even partition is not a claim about actual μ normalization; it only prices the already fixed normalized comparison.

For probability densities p,q define J(p,q)=∫(p−q)²/[2(p+q)]. Its square root is a metric, by Hilbert embedding t↦p exp(−tp), integrating t≥0 and the base coordinate; squared norm difference equals J. Further J≤Hellinger²≤D(p||q). Therefore
    sqrt(J(μ+,μ−)) ≤ 2 sqrt(.000122430)+sqrt(Hellinger²(ν+,ν−)).
This yields **actual centered static sign posterior E_{̅μ} d²≤.040959613751686**, versus previous density-projected .216869762, >5-fold tighter. No new confidence event.

## 3. Real forward path sign posterior and geometric midpoint

Centering the active signs as in the previous clock proof, b_σ=b_e+σG, and the posterior d_t of the latent sign under the equal forward mixture has
    dd_t=(1−d_t²) G(Y_t)·dW_mix/√2.
Its initial value is the true static centered sign posterior. Itô and the already strictly priced original clock (1/2)∫ E||G||²≤.024216085512361 give E d_T²≤.065175699264047. The same holds for the reversed mixture; the sign posterior under the arithmetic mixture of both directions has no larger second moment by conditional Jensen. These are sign-label information, not the direction posterior.

In the exact log-mean decomposition of the centered sign path law, set τ=tanh u=(g_+−g_-)/(g_++g_-), with g_σ=√(p_σq_σ), m_σ=(p_σ+q_σ)/2. Let m=(m_++m_-)/2, g=(g_++g_-)/2, r=m−g≥0. The actual sign posterior d=(m_+−m_-)/(m_++m_-) satisfies |τ−d|≤2r/m, hence m τ²≤m d²+4r. For stationary directions Iσ equal both KLs, H²(pσ,qσ)≤Iσ/2: x atanh x≥2(1−√(1−x²)) by derivative/AM–GM. Thus ∫r=(H²_++H²_-)/4≤I_full/4. Using earlier actual I_full/2≤.0122768290 yields E_m τ²≤.08972935721 (and also smaller log-mean-weighted norm since logMean(p,q)≤m). Retain sign and direction distinctions: this bounds a sign posterior factor in the A log mixture, not a direction posterior or KL endpoint.

No new physical trajectories, confirmation or Gate D. Next price the paired conditional time-odd mass response/product using this actual smaller sign-overlap and the proved endpoint derivative. The general sign posterior upper alone cannot resolve the weak A camera slope.
