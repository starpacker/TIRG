# 原五帧 power detector：Laguerre/Poisson-count 归一化核验及 signed compact + reachable tail 混合界

Pure mathematics. Independent audit of `tirg_power_detector_laguerre/REPORT_ZH.md` §§1–4 and combination with `fn_field_power_detector_tangent/ACTUAL_POWER_DETECTOR_REACHABLE_TANGENT_PRICE_ZH.md`. Original independent circular complex Gaussian detector, b,c power movie, h=.004, normalized actual filter history. No physical samples/integration, no confirmation. Detector noise is actual physics, not Gaussian latent approximation. Estimates conditional on each true reached history; no population/critical bound assumed.

## 1. Verify Laguerre normalization and signed Parseval

For dimensionless ζ_i=S_i/ν_i, R_i=|Y_i|²/ν_i, gζ=e^(-r−ζ) I0(2√ζr). Actual Laplace transform E e^-s R=(1+s)^-1 exp(−ζ s/(1+s)). Standard Laguerre generating function (1−t)^−1 exp(−r t/(1−t)); expectation equals exp(−ζ t), hence E L_n(R)=(-ζ)^n/n!. Therefore T_α(R)=∏ (-ν_i)^α_i α_i! L_α(R) exact unbiased S^α. Orthonormal base G0=Π exp(−r_i), product L_α. Signed detector image u=π_q^- g has coefficient ∫u L_α=(-1)^|α| π_q^- ζ^α/α!, and Parseval when u/G0∈L²(G0) and exchanges justified. Squared sum for fixed gζ is Π I0(2ζ_i), since I0(2ζ)=Σ ζ^{2n}/(n!)². Signs disappear only after **squaring complete signed moment coefficient**, not independently each underlying term. Zero α constant for full normalized tangent since mass zero. For finite chosen T_α centered by actual history, Cauchy projection lower μ^T H^+ μ correct, μ must lie in image if score finite. Gram measured in true detector history law, not orthogonality under base G0. Negative Laplace c(hist)=E e^-Σζ>0 lower from I0≥1; Jensen E upper of −logc not conditional uniform lower from unconditional moments. Root finite signed TV compact tail via Minkowski correct.

## 2. Derivative-aware moment coefficients from actual reached transport (no signed state density)

Use previous clean-power projected coefficients normalized wrt ζ. For one frame any tangent q=a or λθ, represent conditional observed score z_q=u/ℓ with
    u(r)=E_{pred}[ Σ_{|β|≤2} c_β(S) ∂ζ^β gζ(r) |hist].
For first score c0=bar W_a, c_{e_i}=bar A_i,a/ν_i. Mixed c0=bar Wλθ,c_{e_i}=bar B_i/ν_i,c_{2e_i}=bar(Aλ_i Aθ_i)/ν_i²,c_{e_i+e_j}=bar(Aλ_i Aθ_j+Aλ_j Aθ_i)/(ν_iν_j). Bars actual conditional means given clean S & history, not products of means. Conditional tangent measure may be derivative functional (no TV needed). By differentiate exact Laguerre moments,
    a_α =∫u L_α =(-1)^|α| Σ_{β≤α} E[c_β ζ^{α−β}/(α−β)!|hist].
This is exactly signed visible moment derivative π_q^- ζ^α times (-1)^|α|/α!. Retains mixed coefficient cancellation before norm. The derivative kernel ∂ζ^β gζ/G0 has coefficient vector shifted by β; norm²=Π I0(2ζ_i), same as base for fixed ζ (no extra factorial because derivative cancels coefficient). Uniform L² analytic differentiation on bounded ζ follows from factorial series convergence. Thus full Parseval sufficient if E Σ|c_β| sqrt(Π I0(2ζ_i))<∞, not assumed for latent tails. The compact method below removes this global exponential condition.

## 3. Hybrid compact signed inverse-price + direct actual reachable tail, in quadrature

At fixed history choose C={Σζ≤B}, T=C^c. Split *after* exact derivative representation:
    ℓ_C=E[1_C gζ],  u_C=E[1_C Σ cβ∂^βgζ], and similarly T.
This does not differentiate indicator 1_C (that would be another physical tangent with boundary). Although full tangent mass0, compact contribution α=0 may not zero because split weight W, so keep α=0 in compact partial sum. Let a^C_α same signed coefficient with 1_C inside expectation. Compact Parseval valid if projected cβ L1(C) finite. For |α|>N, Minkowski plus ∑_{|γ|=m} ζ^{2γ}/(γ!)²≤(Σζ)^{2m}/(m!)² yields
    Tail_C(N) := ||(a^C_α)_{|α|>N}||₂
      ≤ Σ_β E[1_C |cβ|] (Σ_{m>N−|β|,m≥0} B^{2m}/(m!)²)^(1/2).
For starting m0=max(0,N−|β|+1) with m0+1>B, tail sum ≤ [B^{2m0}/(m0!)²]/[1−B²/(m0+1)²] by successive positive term ratio (direct bound otherwise using series). Exact signed low coefficients price, no whole-field tangent norm. Compact denominator ℓ_C/G0≥c_C=E[1_Ce^-Σζ]≥e^-B P(C)>0 if positive compact mass. 

For tail **use true detector denominator**, not G0. Prior exact detector derivative contraction (compound Poisson Exp additivity and conditional orthogonal Laguerre derivatives) says for fixed ζ, ∫gζ(Σ cβ ∂^βgζ/gζ)²≤Σ cβ². Jensen within restricted predictive mixture mass gives
    ∫ u_T²/ℓ_T ≤ E[1_T Σ cβ²|hist].
No exponential ζ tail or signed-measure TV. Finally positive mixture inequality (u_C+u_T)²/(ℓ_C+ℓ_T)≤u_C²/ℓ_C+u_T²/ℓ_T pointwise. Therefore rigorous actual conditional score upper **in quadrature**:
    **E[z_q²|hist] ≤ c_C^-1 [Σ_{|α|≤N}|a^C_α|²+Tail_C(N)²] + E[1_T Σ cβ²|hist].**
If C empty use direct full derivative bound; if T empty use compact. This is stronger than triangle combining two score norms, avoids global c(hist)^−1 on tails, preserves signed compact moments before square and prices only weighted reachable tail coefficients. Can take min with direct derivative contraction or root full Laguerre/Poisson-count. Actual uniform per-history or averaged history source scaling still unpaid. Compact split must be mathematical bound, not change actual data or observation.

## 4. Poisson–Gamma count proxy audit and small-power limitation

Positive exact mixture gζ(r)=Σ Pois_ζ(n) Gamma(n+1,1)(r). Root §4 definitions w_n=π^- p_n, δ_q,n=π_q^- p_n correct, absolute summability/domain as stated. Positive-kernel Cauchy or conditional expectation yields actual score L²≤Σ δ²/w. If radial signed tangent t_q=dπ_q^-/dπ^- exists, Cauchy gives count tail over Σn>N ≤E[t_q² P(Pois(Σζ)>N)], and on Σζ≤B, threshold N+1>B Chernoff upper e^-B(eB/(N+1))^(N+1) correct by Poisson family monotonic mean. Must retain weighted t_q tail, not ordinary radial probability. This is an exact alternative without c inverse but may be stronger than actual detector score. No finite radial density derivative assumption in our hybrid.

For derivative transport representation can express δ_n=E Σ cβ∂ζ^β p_n. Charlier derivative ratios exact orthogonality at ζ>0: generating product
    E_{Pois(ζ)}[(p_N(ζ+t)/p_N(ζ))(p_N(ζ+s)/p_N(ζ))]=exp(ts/ζ).
Comparing Taylor coefficients gives E[(∂^m p/p)(∂^n p/p)]=δ_mn m!/ζ^m. Product channels similarly. Thus sufficient upper on count proxy is E Σβ cβ² ∏β_i!/ζ_i^β_i, when paid. At small true power, first radial tangent A_i=∇S_i·U∼sqrt(S_i)U cancels inverse ζ_i for degree1; product of two such tangent coefficients similarly cancels degree2. **Mixed first derivative B_i includes Uλ,i·Uθ,i** from Hess S, not forced to vanish at S→0. Hence B_i²/ζ_i may diverge for regular 2D complex amplitude law (S near zero positive density), even while actual noisy power score finite. At exact ζ=0 count tangent mass into n=1 can be nonzero against zero probability; aggregate predictive mixture may regularize but latent count energy bound fails. Gamma smoothing really removes this artificial singularity, as our Laguerre derivative contraction is uniform all ζ≥0. Thus inability to pay count proxy is not negative physics.

## 5. Five-frame application and scope correction

Root §3 initial power frame zero holds for **all λ,θ** of actual stationary homotopy: true ρσλ differs by odd σλd, detector even, θ independent. At origin λ=θ=0 all first-order projected scores vanish by parity. For later actual frames, apply compact hybrid or count bound individually to actual predictive first and mixed score sources, then exact martingale innovations/covariation rectangle. Same actual history needed; no pooling unrelated static moments or old roots. Pure static R3 evidence does not pay projected coefficients/weights across physical critical family. No new physics or Gate change.
