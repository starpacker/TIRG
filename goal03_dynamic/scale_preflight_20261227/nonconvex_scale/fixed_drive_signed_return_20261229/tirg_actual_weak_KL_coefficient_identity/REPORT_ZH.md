# Exact actual original finite-R weak KL coefficients: the precise J² versus mixed λJ competition

This follows actual R3 full movie weak-ordering proof and finite-gap B sign. No new sample. True original passive path P0, same five-frame detector. Let L_g=r_g(X0) exp(g M−g² Q/2) as in weak_camera_ordering. At fixed R, actual stationary Taylor coefficients in every finite Lp by high-order finite differences/interpolation, plus true Girsanov exponential moments, imply any prescribed finite-order Taylor expansion of L_g in fixed finite Lp (use sufficiently high L² Taylor degree and interpolate, then product expansion). For each actual camera X let
    l_{g,X}=E_0[L_g|Y_X]=1+g a_X+g² b_X+...,
    a_X=E_0[s+M|Y_X],
    b_X=E_0[s_2+s M+(M²−Q)/2|Y_X],
where s=∂_g r_0 and s_2=(∂²_g r_0)/2. These are actual full movie conditional responses, not Gaussian moments. All true fixed inverse density moments remain bounded locally. Playback R is measure-preserving for P0 movies.

Because time reversal is an involution, its KL equals half Jeffreys:
    I_X(g)=1/2 E_0[(l_{g,X}−l_{g,X}^R) log(l_{g,X}/l_{g,X}^R)].
Use scalar Taylor expansion of log around 1 with integral remainder for l>0, which is bounded by C_k |l−1|^k(1+l^−k) for each fixed order. Holder, arbitrary fixed positive/inverse moments and actual finite-order Lp expansions give actual KL Taylor coefficients with controlled remainder (no pointwise small likelihood assumption).

## Original A: fourth-order coefficient is an exact full conditional projection

Physical half-period translation on A and simultaneous field inversion imply l_{g,A}=l_{−g,A} as true observed densities, so a_A=0, every odd coefficient zero. Therefore
    **I_A(g)=g⁴/2 ||b_A−b_A^R||²_{P0,A}+O_R(g⁶).**
The previous true hidden q=2b two skew arms give nonzero intermediate dynamic couplings but not a lower on this full coefficient; symmetric insertion, opposite orientations and endpoint score remain. The actual projected weak pure J² short-lag competitor is not sufficient to assert this h=.004 coefficient positive. If its projected norm vanishes the true leading power may be higher.

## Original B: quadratic exact positive coefficient

Global field inversion maps g to −g with all B readings changing sign; playback commutes with sign, so I_B(g)=I_B(−g), even without l_B even. Taylor through cubic with controlled quartic remainder yields
    **I_B(g)=g²/2 ||a_B−a_B^R||²_{P0,B}+O_R(g⁴).**
The actual frozen .004 finite-gap signed contrast and original detector variance prove that coefficient >6.68e−8 nat. Thus A/B ratio is O_R(g²); if true b_A−b_A^R nonzero it is Θ_R(g²), not shown at fixed h from existing proof.

## Two physical sources and competition, with no hidden cancellation assumption

Use λ gradient physical Vλ and nonconservative J VJ. Define a_{i,X}, b_{ij,X} as multivariate Taylor coefficients of actual observed density, with b_{λJ} carrying full mixed coefficient (no 1/2). On J=0 entire stationary path reversible, so all pure λ playback differences vanish. Original A simultaneous sign symmetry kills odd total orders. Thus with measurable Hilbert vectors
    U_A=(b_{λJ,A}−b_{λJ,A}^R), W_A=(b_{JJ,A}−b_{JJ,A}^R),
    T_B=(a_{J,B}−a_{J,B}^R),
actual full-film density contrast has
    D_A(λ,J)=J(λ U_A+J W_A)+O_R(|J|(|λ|+|J|)^3),
    D_B(λ,J)=J T_B+O_R(|J|(|λ|+|J|)).
These uniform-in-small-chart finite-R estimates follow by the factor J integral along the chart with bounded higher real Lp derivatives, and A even total parity. Positive/inverse likelihood bounds as above then give
    I_A(λ,J)=J²/2 ||λ U_A+J W_A||² + O_R(J² (|λ|+|J|)^4),
    I_B(λ,J)=J²/2 ||T_B||² + O_R(J² (|λ|+|J|)^2),
where B's odd total degree in KL remainder vanishes by simultaneous global sign inversion. Inner-product cross 2λJ〈U_A,W_A〉 can have either sign. In A, log remainder is O((|λ|+|J|)^4) because both densities start at total degree two; for factor-J refinement use log difference integral:
    log l−log l^R = D∫₀¹ [t l+(1−t)l^R]^−1 dt,
so log multiplier differs from 1 by O_R((|λ|+|J|)^2) in fixed Lp for A (and O_R(|λ|+|J|) for B). Actual B leading coefficient positive from the pure-J proof.

The entire target critical Jp scaling now requires controlling this actual conditional combination and not merely nonzero individual Hodge elements. If pure J² decays more slowly than λJ, it must be excluded/suppressed quantitatively or shown to be absorbed in the independently matched physical p, with true detector and full-history projection, and uniformity/critical normalization. This finite-R theorem proves neither the needed coefficient suppression nor the fixed g=.02 weak expansion applicability. Gate D remains NOT PASS.

For the factored B remainder, define the continuous C² extension of I_B/J² across J=0 by the exact integral factor D_B/J=∫₀¹∂_J D_B(λ,tJ)dt and log multiplier above; actual finite-order Lp Taylor and bounded reciprocal moments justify differentiating the multiplier (or its finite expansions). Global sign inversion gives I_B(-λ,-J)=I_B(λ,J), hence the extended ratio is even in the simultaneous parameter change and its first derivative at (0,0) is zero. This explicitly yields O_R(J²(|λ|+|J|)²), including along J→0 faster than λ, rather than an unfactored O((|λ|+|J|)^4) remainder.
