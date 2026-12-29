# Exact R3 direct-source certificate independent audit and specific hidden correction

Audit `tirg_actual_B_R3_direct_source_certificate/{REPORT_ZH.md,certify.py,CERTIFICATE.json}` PASS. Independently ran certifier in /tmp without overwriting frozen file; exact generated JSON SHA ae094ac905824817997dd2279d53a6135eea2bfc1d2cfd7208f916b3071a78ed equals frozen. Direct E_actual G lower .0004168613467552932, strict floor .0004. Original density source q_i=K_i+2.974, shift .824, radius² .1807880010842570 in archived `fn_history_original_typical/bc_actual_small_source/ACTUAL_BC_STATIC_SIGNED_SMALL_WICK_BOUND_ZH.md`, original actual power intervals in `fn_history_ama_sources/ACTUAL_AMA_TRIAD_SOURCE_IDENTIFIABILITY_ZH.md`; e=(0,1,0) equals earlier K9 a by actual cubic spatial symmetry. No mixing passive calibrated or discrete MH. Positive-arm density comparator used only for inversion-even direct angular source, so Eρ_s equals Eρ+.

Exact invariant triad I1=S_e+3S_c,I2=S_b+2S_c, complex triad derivative real (I=imag invariant), w rational polynomial in ξ=(.5S_e−.5S_b+.5S_c)/Q and η=1000I²/Q³. The reference exponential powers independent, Gamma(3) total scale radial moments E√T=15√π/16, E T^(3/2)=105√π/32, E T=3. Uniform phase moments sin^{2j}=binom(2j,j)/4^j. Exact Dirichlet series recurrence C_n of (1−d_e x)^−(a+1)(1−d_b x)^−(b+1), coefficient fac=n!/(M+3)_n times base, positive binomial tail bounded by dmax^n and ratio decreasing for den≥1. Rational square-root/Machin interval and projection variance formula valid. χ² comparator with changed λ_c=3λ_e+2λ_b exactly proves isolated radius insufficiency, not actual model counterexample. No new data.

## Exact target-specific hidden correction

q=∇_x f even under sign inversion, f=Z Q^-3/2 w(ξ,η). Hidden ordinary active β_H even, mixed conservative ∇Hmix odd. True stationary mixture correction transforms to single actual positive arm:
 R_hidden=g E_s β_H·q−E_s[d∇Hmix·q]=Eρ+[q·(gβ_H−∇Hmix)].
Thus one actual scalar, potentially priceable jointly with direct visible source under same archived density ball; no separate unrelated arm norms.

Analytic γ only: conditional on visible x, hidden field mean constant m0=.824, covariance translation invariant, independent hidden variables. Eγ β_H|x=0 (nonzero charge HH mean zero, LH hidden mean gradient zero). H1 force mean zero because hidden third moment spatial constant; H2 force mean radial killed exactly by q; H3 mean=(u/6)m0∫φ_L³=2u m0 Z. Hence comparator correction mean exactly −2u m0 Eγ Γ(Z,f), not zero. Compute
 ΓZZ=.5(S_eS_b+S_eS_c+S_bS_c), Γ(Z,I)=0, Γ(Z,Q)=7Z,
 Γ(Z,ξ)=(.5−7ξ)Z/Q, Γ(Z,η)=−21η Z/Q.
Therefore
 Γ(Z,f)=w Q^-3/2[.5Σpair−(21/2) Z²/Q] +Z² Q^-5/2[(.5−7ξ)wξ−21η wη].
Exact rational comparator integration in hidden_gamma_mean.py uses same original series engine; extra phase moment sin^{2j}cos² =binom(2j,j)/(4^j(2j+2)). Outputs HIDDEN_GAMMA_MEAN.json with outward interval:
 Eγ Γ(Z,f)≈.012641587236982296,
 Eγ hidden correction≈−.020833335766546824 (u=1).
Direct comparator 18g Eγ G≈+.003362641584; combined comparator ≈−.01747069418. These are rigorous analytic comparator means, NOT actual rho sign or hidden residual bound. In particular direct positive source can plausibly be outweighed and should not be treated as actual p_B certificate without signed joint pricing.

One exact comparator variance floor: conditioning on x and hidden X0 while averaging other hidden Gaussian variables yields conditional correction −2u X0 Γ(Z,f), by same spatial constant arguments. Orthogonal hidden zero fluctuation of variance1/2.974 therefore contributes at least 4u²/2.974*(EγΓ)^2 to any residual after subtracting visible power constraints; SD≥.01465, density-radius fee≥.0062. The complete variance may be larger. For each other hidden real coordinate j, first centered Gaussian chaos coefficient of correction, conditional on x, can be obtained exactly by Gaussian averaging: 18g∫q_field ∇φ_L·∇e_j−u m0∫q_field φ_L e_j−(u/2)∫q_field φ_L² e_j, H1 linear contraction charge j orthogonal to selected q. Remaining genuine second/third hidden chaoses require additional covariance price. This is a tractable sparse conditional polynomial route, not proof actual hidden sign.

No new physical integrations, critical p_B/Jp or Gate D claim. Audit and exact comparator evidence only.

## Exact combined projection mean and a decisive hidden third-chaos obstruction to the simple density-radius price

Extended hidden_gamma_mean.py also integrates Eγ[S_i Γ(Z,f)] using identical rational moment engine, multiplying by radial 105√π/32 instead of 15√π/16. Combine exact outward direct-source mean/cross values from frozen CERTIFICATE.json and hidden mean/cross. Project total scalar C=18g G+R_hidden onto actual known S_e,S_b,S_c moment constraints. Result exact outward combined projected mean interval [−.017518437708306,−.017498222718772]. This includes actual certified power moments but not unobserved residual expectation.

There is an irreducible variance component of this residual in centered hidden Gaussian third chaos (analytic comparator only). The H1 force contains coefficient −u/6 P_L :φ_H³: with hidden field centered around m0; all other hidden active/cross forces are degree≤2 in centered hidden field or lower chaos. Visible direct term and any visible-only projection are orthogonal to this third hidden chaos. Translation invariance of γ gives diagonal real Fourier pair covariance, each real quadrature variance
 v_i=(u²/6) Σ_{p,q,r∈H,p+q+r=i} (a_p a_q a_r)^−1,
with original R3 exact retained mask, a_p=K_p+2.974. Real/complex normalization: E|:φ_H³:_i|²=6 Σ, and each real orthonormal quadrature has same variance by nonzero charge rotations (√2 factor in real coordinate). Thus combined residual variance ≥Σ_i v_i Eγ||∇_i f||².

`hidden_gamma_third_floor.py` computes each v_i exactly by rational ordered triples. To integrate angular gradient squared, let θ be triad phase and t=sin²θ, P=SeSbSc, w polynomial Wpoly/Q^6 (Wpoly degree6 in powers, polynomial in t). f=√P cosθ Wpoly/Q^{15/2}. For each mode i with Q coefficient w_i, define R_i=(Q−15w_i S_i)Wpoly+2 S_i Q ∂_{S_i}Wpoly. Polar metric in its real pair exact:
 ||∇_i f||² = (P/S_i)(1−t) R_i²/(2Q^{17}) +(P/S_i)t[−Wpoly+2(1−t)∂_t Wpoly]²/(2Q^{15}).
Every numerator polynomial (P/S_i product other two). Radial homogeneous degree −1 in powers gives E T^-1=1/2. Binomial phase and rational Dirichlet series same engine, now denominator17/15, validated ratio tail <1. Actual exact outward norm intervals displayed:
 q_e² mean [.0300361511709895,.0300361511710041],
 q_b² [.0430108448950247,.0430108448950738],
 q_c² [.1143721472368371,.1143721472368786].
Mode variance displays .02609642618574868,.02270366937364618,.016285584020508535. Result third-chaos residual variance lower >.00362295, exact rational assertion; SD≥.0601910077781. Therefore using the available density-radius **upper** .425192 in simple Cauchy residual estimate gives an enclosure halfwidth at least .02559, exceeding magnitude .017519 of projected mean. This particular density-radius+power projection method cannot certify either sign of total source, even before other hidden chaoses. This does NOT show actual sign unknown in principle or impossibility under stronger actual stationarity/positivity/density constraints. In particular do not interpret comparator variance floor as actual residual fluctuations or actual density radius lower.

Reproduction exact new files `hidden_gamma_mean.py`, `HIDDEN_GAMMA_MEAN.json`, `hidden_gamma_third_floor.py`, `HIDDEN_GAMMA_THIRD_FLOOR.txt`. No physical integration. The precise next missing price is actual correlated hidden cubic contribution under density stationary constraints, not more visible-only invariant weight optimization.
