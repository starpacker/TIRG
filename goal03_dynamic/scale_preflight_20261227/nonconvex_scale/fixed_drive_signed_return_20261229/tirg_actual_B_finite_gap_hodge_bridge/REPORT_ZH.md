# Actual original R3 passive at h=.004: strict signed pure-J weak-current propagation through the ORIGINAL B camera triad

**What is new:** the actual interacting passive finite-gap signed Duhamel response is certified, not just Gaussian model, h→0 slope, or passive symmetric covariance. Original R3 r=u=1, physical pure J drift V=−2P(φKφ), original B modes a=(1,0,0), b=(1,1,0), c=a+b=(2,1,0) (b is conjugate of the stored camera direction), original h=1/250=.004. No physical acquisition, no confirmation, no camera parameter change. This establishes a genuinely nonzero J weak direction at the fixed frame gap; it does not assert a finite original active g=.02 lower or the asymptotic Jp exponent.

Let f=X_c, g=X_a X_b, j=V−grad s with the actual stationary passive first score, and T=j·grad. N=(A_2^mu)^(-1)dV, closed. Actual source <f,Tg>=<N,d(bar f)∧dg> has independently sealed strict real interval [−.142154617035,−.0617390861] (fn_field_R3_B_hodge_cross). Need pay full true propagation at h. Define

    J_h = ∫_0^h <P_t f, T P_{h−t}g>_mu dt
        = ∫_0^h <N,d(P_t bar f)∧d(P_{h−t}g)>_mu dt.

Here P_t is the actual passive interacting selfadjoint semigroup, not OU. All complex quantities have real invariant projection by physical inversion.

## 1. Actual neutral odd two-form gap and L² norm

A_2^mu≥A_0+Hess U^[2]≥A_0+diag(K_k+K_l+2r) on antisymmetric covectors. N,M lie in neutral translation character and odd coefficient parity (physical pullback parity also odd). Component (k,l) has scalar charge −k−l. If both nonzero, their stiffness sum≥18 and scalar odd gap≥1, yielding ≥21. If one zero and another nonzero, stiffness sum≥9 and odd nonzero scalar charge gap≥10 by the actual Witten shortest-path lower (see tirg_actual_passive_charge_parity_gap). Both zero impossible by antisymmetry. Hence a_mu form coercivity ≥21 ||·||² on this sector. Actual Gaussian analytic linear trial M has ||M||_mu≤4.76137287 from the true power intervals. The actual controlled Hodge residual gives ||delta_mu(N−M)||≤23.603, and d(N−M)=0. Thus

    ||N||_mu ≤ 4.76137287 + 23.603/sqrt(21) < 9.912.

## 2. Actual gradient semigroup Duhamel, no rate substitution

Use scalar rates λf=K_c+5/2=47.5, λg=K_a+K_b+5=32 only to define trial functions. E_t=P_t f−e^(−λf t)f and F_s=P_s g−e^(−λg s)g. Weighted gradient semigroup intertwining dP_t=P_t^(1)d, and actual convexity Hess U≥r>0 imply L^p contraction of the 1-form semigroup (pointwise domination by scalar Markov semigroup times e^(−rt), via Feynman–Kac; extend to complex real pair). Duhamel, with actual generator A_0, gives

    ||dE_t||_4 ≤ C_f ∫_0^t e^(−λf u)du,
    ||dF_s||_p ≤ C_gp ∫_0^s e^(−λg u)du, p=2,4.

C_f=||d[(A_0−λf)f]||4, etc. These are actual polynomial drift residuals. With γ stiffness K+5/2 and actual certified dμ/dγ≤9.665, exact rational Gaussian Wick enumeration for the gradients gives chaos squared norms:
    f residual rank 2: 2.6257549421306257; rank 0: .03696636130152675;
    g residual rank 3: .6862213470717923; rank 1: .07334037166028992.
The printed numbers are only displays; check.py keeps exact rationals. For rank-two centered real Gaussian chaos Q, E Q^4≤15(E Q²)^2 by diagonalizing the symmetric quadratic and Wick identity (equality rank one). Extend to a vector by Minkowski on sums of component squares, including complex coordinates expressed as real pairs. For rank 1 and 3 use generic Gaussian hypercontractivity 3^(n/2) in L4. True actual density cap transfers the norms; actual quartic moment intervals give ||X_a||4≤.3563646203, ||X_b||4≤.2648037134. Thus rigorous conservative bounds C_f≤5.961773943, C_g4≤8.416574279, C_g2≤2.709458251.

## 3. Cubic invariant wedge projection; exact geometric reduction

Since N invariant under full 48 signed permutations, average each wedge before the pairing. For any term e_k∧v where e_k is a fixed coordinate leg with orbit n, group by its image. Each unordered wedge entry receives contributions from at most two image legs; Cauchy then group Jensen gives
    || avg_G(e_k∧v) ||² ≤ (2/n)||v||².
This needs no independence or correlation approximation. Norms are actual L²_mu and the group is unitary. Orbit sizes: a has n=6, b has 12, c has 24. Expand the true wedge exactly:
    d(P_t bar f)∧d(P_s g)
      = e^(−λf t−λg s) C_0
        + e^(−λg s) d(bar E_t)∧dg
        + e^(−λf t) d(bar f)∧dF_s
        + d(bar E_t)∧dF_s.
Use dg=X_b dX_a+X_a dX_b. For first residual term apply fixed leg factors sqrt(2/6),sqrt(2/12), then Hölder L4×L4. For second apply sqrt(2/24) with L² gradient. Last use Hölder L4×L4 with group contraction only.

For s=h−t, mean over t of the single time factor ∫₀ᵗ e^(−λu)du ≤ h/2−λh²/6+λ²h³/24, by rigorous exponential Taylor upper. Mixed average ≤h²/6. Dropping other positive damping factors only enlarges errors. The three average actual wedge error norm caps are .003343012126, .001499698509, .000133807236. Multiplying by true ||N|| gives total normalized signed current error upper **.04932709450**.

Main term retains actual instantaneous source negative margin .0617390861. Jensen gives mean exp(−λf t−λg(h−t))≥exp(−h(λf+λg)/2), and alternating cubic Taylor gives exact rational lower. Their product is >.05266162244. Consequently
    Re J_h/h ≤ −.05266162244+.04932709450 < −.00333452794,
    **Re J_h < −1.3338×10^−5.**
check.py verifies exact positive rational margin; code contains no empirical fit or integration, Gaussian only analytical comparator. This is a true fixed-h result with all propagation remainder priced; it is not extrapolating from h→0.

## 4. Operational implication for actual original Gaussian detector and weak KL

For a differentiable stationary physical perturbation εV with actual stationary law μ_ε, the skew generator part has derivative T at ε=0. Conjugate L²(μ_ε) to L²(μ_0) by sqrt density; at ε=0 the skew part is zero, so its derivative is still T, and endpoint test changes cancel in the zeroth-order antisymmetric contrast. Thus derivative of E_ε[bar f(X0)g(Xh)−bar f(Xh)g(X0)] is 2J_h (take real part). This is the actual stationary weak contrast at fixed h, and its derivative is strictly negative.

Original B has its six real quadratures with a fixed full-rank linear camera calibration and independent Gaussian exposure noise. For Y=D x+η use the actual linear unbiased estimators ℓ_k Y of X_k (complex unitary quadratures). At a single frame, g estimator=(ℓ_aY)(ℓ_bY)−ℓ_aΣℓ_b^T is exactly conditionally unbiased for X_a X_b. The two-frame products have the same expected contrast by independent exposure noise. They are legitimate polynomials on the original readings, with finite moments due to actual quartic confinement and Gaussian noise. No changing the detector, frame gap or choosing new physical data. Consequently actual noisy original B has a nonzero first weak direction contrast on the first two frames of the five-frame movie. Its finite-R score norm is nonzero, and the weak KL quadratic coefficient is strictly positive when using the established finite-R differentiable response in score norm. A numerical KL coefficient lower additionally needs the actual detector witness second moment (not claimed here).

Crucial remaining distinctions: pure J perturbation only, not a lower bound at physical fixed g=.02 (nonlinear remainder still required); A-vs-B fixed-drive ordering and R4/R5/R6 or uniform critical θ still need proof; no Jp dominance or Gate D PASS. This result removes the original fixed-gap propagation obstruction for one actual weak B directional source. No new physical integration or confirmation, no Phase04.
