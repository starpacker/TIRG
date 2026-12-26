# Restricted minimum-norm finite-camera tangent and even-rank radial screen

Original nonlinear drift, numerical Euler movie, low-Hodge modeled velocity; Gaussian initial or finite six-time-unit nonlinear numerical burn, not actual stationary KL. No confirmation set. This development tests conditioning and control variance, not formal accuracy.

Let B be 30 fixed orthonormal Gaussian source directions (six visible initial coordinates, six block-constant visible driving innovations per each four frame gaps). For finite past, replace the first six by OU-weighted visible driving coordinates in the last 20 past steps (exact orthonormalization, corresponding OU terminal-seed pullback). If A=D F B is the actual nonlinear camera-path tangent in these directions, b=D F v is the preliminary lifted cubic/product source variation and Σ diagonal camera-noise variance, choose

    h=(AA^*+Σ)^−1 b, c=−A^*h, γ=−Σ^(1/2)h.

Then A c+Σ^(1/2)γ+b=0 exactly, and the squared source-plus-camera compensation ||c||²+||γ||²=b^*(AA^*+Σ)^−1b≤b^*Σ^−1b, the old measurement-noise-only cost. Gaussian negative divergence of complete field is z0+<B^*x,c>+<η,γ>−tr(D_B c). Coefficients are independent of camera noise, but random in forward source, so trace MUST be computed. Derivative
    dc=−dA^*h−A^*(AA^*+Σ)^−1 [db−(dAA^*+A dA^*)h]
propagates exact second tangent of the numerical Euler map (and exponential-Euler past). Independent Rademacher probes in 30 coefficient coordinates give unbiased trace conditional on the path. Thus randomized tangent divergence null holds in probe expectation in exact discrete algebra; finite floating evaluation and sampling are diagnostic. Restricted basis is not the full Hilbert optimal control.

## Results
Gaussian initial two16 paths, 4 trace probes: squared compensation norm drops from 5.845e−5/3.523e−5 to 7.747e−7/4.325e−7 (~75–81 times). Actual development residual MSE drops .000124583/.0000849430→.0000634861/.0000370125. Directional coefficient JVP independent finite-difference check ≤1.10e−13, max Gram condition ~160.

Finite six-unit nonlinear burn, 2×8 paths, 4 probes: compensation squared norm .000132913/.000162012→.000000846318/.000000735730, about157x/220x reduction. Residual MSE .000206575/.000115347→.0000328454/.0000403404. Gram maximum ~166. Trace variance in both diagnostics around 10⁻⁷. Sparse development blocks, no convergence or stationary physical assertion. Compensation norm improvement is geometric and verified by the exact pathwise norm inequality, but likelihood residual remains far above illustrative A scale1.67e−8.

## Radial even-degree attempt
For polynomial F and hidden source h, v=∫₀¹ Q∇F(Px+t h)dt gives h·v=F(x)−F(Px), Gaussian divergence subtracts ∫₀¹ t Δ_HF(Px+t h)dt. At degree≤6 the three-node Gauss rule is exact algebraically for both integral terms; use independent real-Rademacher directional trace probes and seven-point degree-six exact second derivative stencil. Lift via camera compensation. Two8 development blocks: one worsens (.00004675→.00023053), other modestly improves (.00007117→.00006034); probe noise ~2.1–2.3e−5 dominates. No reproducible improvement. Do not scale up this high-variance trace unchanged. Need deterministic hidden contractions or stronger conditional projection before physical certificate.

Reproduce min_camera_control.py, min_burn_control.py, radial_rem_lift.py with corresponding logs/receipts. No actual steady KL change.
