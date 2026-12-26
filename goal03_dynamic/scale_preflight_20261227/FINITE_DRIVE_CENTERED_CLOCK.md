# Real finite-box sign-lift: center the hidden zero mode before pricing the active clock
2026-12-27 Shanghai. Exact rational finite-dimensional proof using the established true stationary density radius, no new physical trajectories. This is a step toward a two-sided movie certificate, not a new KL endpoint or Gate claim.

## 1. Exact centered signs
Original 123-real-mode active stationary SDE has drift b_σ(X)=−(I+K)X−ΠX³/6+σgF(X), g=.02; F is projected gradient-square and ignores the zero mode. For σ=±1 shift the hidden zero mode by σc, c=.824, Y=X−σce0. A and B observe nonzero modes so observations, noise, time reversal and KL are unchanged by this coordinate change. Exact drift is
b_σ^c(Y)=b_e(Y)+σG(Y),
b_e(Y)=−(I+K+c²/2)Y−ΠY³/6,
G(Y)=gF(Y)−cΠY²/2−(c+c³/6)e0.
The parity T fixes A's camera, maps the two centered coordinates onto one another, and preserves b_e while reversing G. The physical + and − centered stationary laws remain sign-related; their average is not asserted to be stationary for b_e.

## 2. Rigorous expected centered clock at actual finite drive
Use the original certified Gaussian comparison γ=N(0,Q^-1), q_k=2.974+9|k|², for the actual + sign centered Y. True density r=dμ^c_+/dγ obeys ||r−1||₂≤.425192 and γr=1 (old conditional certificate). For Fourier output k, coefficient c_{jl}=−9g j·l−c/2, j+l=k. Mean μ0 only at k=0: sum_j c_{j,−j}/q_j−c−c³/6. Real centered quadratic forms Q_i in whitened coordinates have matrices B_i; by translation covariance their covariance C and D=sum_i B_i² are diagonal in real phases, with diagonal values
C_k=2 sum_{j+l=k} c_{jl}²/(q_j q_l),
D_j=sum_{l:j+l retained} c_{jl}²/(q_j q_l).
Thus γ||G||²=μ0²+tr C. The fourth cumulant identity for centered Gaussian quadratic forms gives
Var_γ(||Q||²)=2 tr(C²)+32 tr(D²)+16 sum_ij tr(B_i B_j B_i B_j)
≤2 tr(C²)+48 tr(D²)
since |tr(B_i B_j B_i B_j)|≤tr(B_i² B_j²), by Hilbert-Schmidt Cauchy. Hence sd_γ(||G||²)≤sqrt(2 tr C²+48 tr D²)+2|μ0|sqrt(C_0). Center before Cauchy transferring to actual μ; the constant is not multiplied by the density radius. Independently reconstruct all 123 quadratic forms in rational real/imag Fourier variables; verify 7503 offdiagonal covariances and ALL offdiagonals of D are zero and exact weighted traces match. See audit_centered_sign_clock.py/json.

Numerical outward upper: |μ0|≤.001419109492867, tr C≤2.339887986814074, Var bound≤2.609064585693386. For Γ=(1/2) ∫_0^.016 ||G(Y_t)||² dt, **E_{true stationary} Γ≤.024216085512361** (both signs by T-invariance). This is a finite-drive upper, not asymptotic Taylor. Naive degree-2 fourth moment transfer gave .0903521 for the same shifted field. Unshifted/alternative Gaussian outputs in centered_sign_clock.json are geometry-only comparisons and DO NOT inherit the .425192 stationary density radius unless testing under the original .824-centered law. The alternative shift screen evaluates actual tests in that original Gaussian after translating coordinates; not yet independently audited.

## 3. Bounded initial sign weights and true-reference path remainder
Let νbar=(μ_+^c+μ_-^c)/2, exact true centered sign-stationary average. Take R to be the common even SDE b_e started at νbar (not necessarily reversible or stationary). Then w_σ=dμ_σ^c/dνbar ≤2, and w_++w_-=2. Localized Girsanov, nonexplosion and the true finite-time clock give exact component densities on R: p_σ=w_σ exp(σM−Γ/2), where M=∫G·dW_R/√2 and Γ=quadratic variation. Sign-lift p=(p_++p_-)/2, q is its true reversed density against R^R. Reference may be nonstationary; never set R=R^R unless justified. This avoids a false assumption of known Gibbs preparation, and eliminates unbounded stationary initial density ratios in this *abstract* identity. Actual w_σ remain unknown functions; to evaluate reference projection, they require separately certified approximation.

For even K, Taylor polynomial P_K(z)=sum_0^K z^j/j! is strictly positive for all z (at z<0 remainder has negative sign). On |M|≤b, |P_K(σM)/exp(σM)−1|≤δ=e^(2b)b^(K+1)/(K+1)!. Define p0 as same sign mixture with P_K instead of exp and 0 on |M|>b. No sampling change; this is only a reference measure. Relative pointwise error δ on cap, 1 outside. Under each actual component M=M_P+σΓ with actual martingale M_P and bracket Γ. Hence
Pr_true(|M|>b)≤Pr_true(Γ>t)+2exp[−(b−t)^2/(2t)], b>t.
If φ=a0_C/m0_C for p0,q0, then signed residual r=a−a0−φ(m−m0) satisfies by two-component Cauchy
∫r²/m ≤2∫[(p−p0)²/p+(q−q0)²/q] ≤4(δ²+Pr_true(|M|>b)).
This is a valid floor-*free* weighted residual, with the denominator actually true. It conservatively ignores cancellations in the sign mixture; use direct parity-paired coefficient bounds to improve. Pure mean bound on Γ is insufficient for the targeted error ~10^-10 nat for KL_A near 10^-9: Markov at t=.5 gives an upper ~.048, orders too high. Need high-probability tilted clock and/or exact adaptive conditional density computation, and static sign weights. No original KL endpoint changes. The finite-state parity calibration demonstrates algebraic viability, not physical tail precision.

## 4. Next practical step
Obtain sharp reference and actual clock tail curve from polynomial moment certificate by retaining centered cancellation, not crude Markov. Determine whether conditional reference φ and remaining stationary sign weight errors are feasible. If only absolute TV or high tail bills dominate, explicitly stop that variant and investigate low-rank visible conditional Poisson residual; do not launch large trajectories or unseal confirmation.

### 01:35 screening outcome
Using p-th centered clock moments with Gaussian degree-four hypercontractivity and the existing L² density radius, a conservative tail feasibility calculation requires Γ cap 62.11 and |M| cap120.16 to price residual squared 4e−11; the uniform relative Taylor bound then needs even degree 526. This grossly inefficient sufficient bound is NOT a lower bound on achievable complexity and does not justify simulating large batches. It shows that simply inserting the new mean clock into global high-moment truncation is inadequate. Hidden zero shift scan gives candidate d=.67 with Gaussian expected norm and conservative true expected Γ upper .02160655 rather than .02421609; only shift .824 independently verified. A mere 11% clock decrease cannot cure a 526-degree estimate. A Gaussian weighted gradient projection of G's quadratic part has residual second moment 1.0548410768 (same main Hodge current in original study), gradient 1.2850469100, cross zero. Do not claim this prior Hodge decomposition as new; future idea is to absorb the gradient into each sign's positive reversible reference, preserving sign-lift at observation and using a selective conditional-density residual. 
