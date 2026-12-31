# R148 — Polynomially growing infrared camera budgets: a multivariate martingale comparison after physical sensor noise

31 December 2026. Analytic strengthening of actual zero-field M1 in the already explicitly certified noncritical window, 0≤β≤1/800, R≥10⁶ (fixed physical drive, original sharp sphere, true stationary LS/clock estimates). This bypasses R147's logarithmic dimension cap, not by assuming a joint Wasserstein estimate from Cramér–Wold, but by a dimension-controlled multivariate martingale smoothing estimate. No new physical acquisitions, confirmation access, or original critical Gate D pass.

## Result

Use the same fixed finite count n of physical times in a symmetric grid and fixed Gaussian sensor noise, whitened to identity (same noise and spatial readout operator at every frame). Let d=d_R be the total number of scalar noisy movie entries, m=m_R the number of real Fourier modes in their union, V=R³, and δ=m/V→0. Keep individually normalized sensor row norms uniformly bounded after the √V factor, and a uniform spatial row operator norm for the directional sub-Gaussian bound. In particular reading distinct individual Fourier coordinates at their passive-reference noise normalization satisfies these conditions as in R135/R147.

There are positive constants a,C independent of d,R such that, if G_R is the Gaussian with the *actual observed* covariance,

    TV(P_R,G_R) ≤ C d δ^a.

The actual same-covariance Gaussian G_R is time-reversal invariant by the original M1 spatial translation/inversion symmetry, for any number of rows on each frame. Thus τ_R=TV(P_R,P_R^rev)≤2C d δ^a. With the same sensor noise and actual LS tails,

    I_R = KL(P_R||P_R^rev) ≤ C τ_R [d+1+log(1/τ_R)]

for 0<τ_R≤1 (and I_R=0 if τ_R=0). In particular when 2C d δ^a is sufficiently small,

    I_R ≤ C' d δ^a [d+1+log(1/δ)].

If d≤δ^(−a/4), it follows I_R≤A δ^(a/2) (for δ sufficiently small). This permits a *polynomially diverging number of individually read modes* m≈V^s at fixed n frames for every sufficiently small fixed s>0 with s<a/(4+a). They can be chosen as actual lowest physical modes, hence all wavevectors tend to zero. The original R138 only treated fixed dimension; R147 obtained logarithmic growth. Neither a nor the sufficient s is numerically optimized or a critical exponent. The result is volume-uniform in the actual explicit noncritical mass window and does not imply anything about deep shifted criticality. The true full-state EPR ≥2.4×10^-9 V on the same window, so the retained fraction remains O(V^-1 δ^(a/2)) at fixed nonzero-duration physical movie.

## 1. Multivariate true transition martingale and concentration of every bracket entry

For every scalar latent row at its observation time t_i, write F_i(X)=<φ_i,X>, normalized φ_i supported in the retained m-mode union, ||φ_i||≤K. The actual centered U_i=√V [F_i(X_(t_i))−E F_i] decomposes as

    U_i=M_i+E_i,

with M_i the true centered transition martingale from t_i−L to t_i on the stationary path, and E_i its remote-history term. The same common path drives all the martingales. Each row uses the original frozen dynamics. The original stationary Poincaré and physical semigroup contraction give ||E_i||₂≤C exp(−cL), ||U_i||₂≤C and ||M_i||₂≤C. Therefore

    E||U−M||² = ∑_i E|E_i|² ≤ C d exp(−2cL).

Regard the d-dimensional vector M_t as a single continuous martingale from the earliest window start to the latest observation, stopping each row at its target time. For indices i,j the bracket density is

    dot Q_ij(t)=2 1_(I_i)(t)1_(I_j)(t)<u_i(t,X_t),u_j(t,X_t)>,

where u_i is the gradient of the true transition semigroup acting on F_i, and I_i=[t_i−L,t_i]. Q_t is matrix valued nondecreasing in PSD order. Let A_t=E dot Q_t. No independence of any bracket and martingale is needed.

The original R136/R138 Hessian fourth trace and Poincaré bound, uniformly in the individually bounded row sources and their Fourier support, yield

    Var(dot Q_ij(t)) ≤ C exp(CL) (m/V)^(1/2).

Hence at each t, by Jensen on the Frobenius matrix norm,

    E||dot Q_t−A_t||_F ≤ C d exp(CL) δ^(1/4),

summing d² entries under the square root. These estimates involve only the fixed number n of time windows, even with d growing, since all rows of a given frame share the same time window. Their union length is ≤nL. Integrating and enlarging the exponential constant gives

    ∫ E||dot Q_t−A_t||_F dt ≤ C d exp(CL) δ^(1/4).       (1)

The exponential-in-L estimate is exactly the true trace/bracket input in R138, not an assumption of an independent-site static CLT.

## 2. Gaussian smoothing of a vector martingale without dimension-exponential loss

This step is general. Let a centered continuous d-vector martingale M_t have absolutely continuous bracket Q_t, deterministic A_t=E dot Q_t, and bounded-integrable trace/bracket as above. Write

    B_t = I + ∫_(t)^T A_s ds.

This is positive definite with B_t≥I in PSD order. For every real bounded test f with ||f||∞≤1, define

    F(t,x)=E f(x+ B_t^(1/2) Z), Z~N(0,I_d).

Because B_t has a fixed convolution floor, F is spatially smooth; its a.e. time derivative is the backward covariance heat equation

    ∂_t F=−(1/2) tr(A_t Hess_x F).

For any real symmetric matrix H, differentiating the Gaussian density gives

    tr(H Hess_x F)
       = E[f(x+B_t^(1/2)Z) (Zᵀ B_t^(-1/2) H B_t^(-1/2) Z
                              − tr(B_t^(-1/2) H B_t^(-1/2))].

By Gaussian quadratic variance, absolute value is ≤√2 ||B_t^(-1/2) H B_t^(-1/2)||_F≤√2||H||_F, since B_t≥I. Therefore ||Hess_x F||_F≤√2, independent of dimension. This is the key dimension-controlled bound; no density lower bound in d dimensions appears here.

Apply Itô to F(t,M_t) and take expectations. The stochastic integral has zero expectation (bounded gradient from Gaussian convolution and finite bracket). If needed approximate the absolutely continuous deterministic covariance in time; the heat identity is a.e. and the integrated derivative is finite for each d. At the initial deterministic M=0, F(t_start,0) is the expectation under N(0,I+E Q_T); at the terminal F(T,M_T) is the expectation under M_T+independent N(0,I). Hence

    |E f(M_T+Z)−E f(N(0,I+E Q_T))|
        ≤ (1/√2) ∫ E||dot Q_t−A_t||_F dt.

Taking the supremum over bounded tests (TV convention half of that supremum) and using (1) gives

    TV(Law(M+Z), N(0,I+E Q_T)) ≤ C d exp(CL) δ^(1/4).   (2)

This is a multivariate distributional comparison in smoothed TV. It is not an unsmoothed joint W₂ estimate, a claim that bracket and driving Brownian are independent, or a substitution of a Gaussian physical process.

## 3. Replace martingale comparator by the true stationary covariance

Use the true coupling U=M+E and the same Gaussian noise channel. Conditional data processing / convexity and Pinsker for two Gaussian translates show

    TV(Law(U+Z),Law(M+Z)) ≤ (1/2)E||E||
                             ≤ C √d exp(−cL).

Let S=Cov(U) and S_M=E Q_T=Cov(M). Since each row has bounded L² and remote-history L² O(e^−cL), each covariance entry changes by at most C e^−cL, hence

    ||S−S_M||_F ≤ C d e^−cL.

For the two Gaussian laws of covariances I+S and I+S_M, interpolate linearly between these PSD-plus-I matrices. The same bounded-test heat differentiation and dimension-free Hessian pairing give TV≤C||S−S_M||_F. (It follows directly from differentiating the Gaussian density along the covariance interpolation.) Thus (2) and the two triangle corrections prove

    TV(P_R, N(0,I+S)) ≤ C d [exp(CL) δ^(1/4)+exp(−cL)].

Choose L=b log(1/δ) for fixed small b>0 with Cb<1/8. Both terms are bounded by powers δ^a with a=min(1/8,bc)>0. All constants depend only on fixed physical model window/frame count/sensor bounds, not d. The covariance comparators are *exactly matched at this finite R*; translation/inversion makes their reversal laws identical by the same R138 covariance argument. This proves τ_R≤2C d δ^a.

## 4. Upgrade total variation to true movie relative entropy in growing dimension

For the centered true forward/reverse noisy densities p,q, R147's Jensen envelope retained dimension:

    p,q ≤ (2π)^(-d/2),
    p,q ≥ (2π)^(-d/2) exp[−(|y|²+C_U d)/2],
    |log(p/q)| ≤ (|y|²+C_U d)/2.

The true noisy movie is uniformly sub-Gaussian in every unit direction, from actual non-Gibbs stationary LS and fixed frame count (group the rows as in R147), with proxy S_*² independent of d. For p and q the radius tail satisfies

    P(|Y|≥x)≤2·5^d exp(−x²/(8S_*²)).

Because q is the time-reversed p, KL(p||q)=KL(q||p), so

    I_R=(1/2)∫ |p−q| |log(p/q)|.

For any 0<τ=TV(p,q)≤1 set a radius H²=8 S_*² [d log5+log(1/τ)] (can add a constant if needed). Inside this ball, the weighted difference is bounded by (H²+C_U d)·2τ/4. Outside, |p−q|≤p+q and the tail integral bound from R147 yields at most C τ (H²+d+1). Indeed ∫_(|y|>H)|y|² p ≤2·5^d(H²+8 S_*²)exp(−H²/(8 S_*²)), and analog q. Thus

    I_R≤C τ[d+1+log(1/τ)].

At τ≤2C d δ^a<1/e, monotonicity of x log(1/x) on [0,1/e] gives the claimed δ bound (if the supplied bound exceeds 1/e the displayed TV-to-KL inequality still holds but may not decay). If d≤δ^(−a/4), then d²δ^a≤δ^(a/2) and d δ^a log(1/δ)≤const δ^(a/2). The KL therefore has a uniform positive-power upper on that algebraically growing dimension family.

The proof uses no independence of physical Fourier modes, no Gaussian latent dynamics, no independent movie approximation within a record, no unknown tail model, no new simulated data. It uses only the certified stationary noncritical M1 inputs and the fixed Gaussian measurement channel.

## 5. Scientific boundary

Actual polynomially growing spatial measurement budgets can fail to recover even a bounded-size arrow signal despite extensive true physical EPR; for an independent-record direction classifier Pinsker implies at least Ω(δ^(-a/2)) observed movies to reach any fixed target error below 1/2. No upper detection bound is claimed. Data processing extends to identical postprocessing of these logged movies, not unrestricted adaptive physical sensing. This result is stronger than dimension-fixed or logarithmic-budget Gaussianization, and it concerns the correct fixed physical clock. It remains entirely outside the as-yet-undecided deeper critical mass values and supplies no common critical exponent, Jp dominance, or formal Gate D pass.
