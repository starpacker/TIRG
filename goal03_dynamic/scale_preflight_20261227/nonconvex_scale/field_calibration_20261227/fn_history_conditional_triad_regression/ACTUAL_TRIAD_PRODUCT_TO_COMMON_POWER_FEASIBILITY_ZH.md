# Actual B triad witnesses → common b,c power: exact conditional C/K regression, Gaussian reference sign, and archived error barrier

Mathematics-only; original R3 actual continuous fixed drive and same five noisy frames h=.004, no new acquisitions. Rotate B so visible pair b=(1,1,0), c=(1,2,0), omitted e=c−b=(0,1,0); geometric equivalence by cubic axis swap. Four-law mixture M, drive sign a=Eσ|Y, mixed direction c_label=Eστ|Y (not mode c). A0=−Re(Y_e,2 Y_b,2 barY_c,2), old actual mid-frame sign witness; O_B old actual four-edge triad time-odd witness with fixed weights. Target signed projection P_S(a c_label) onto common b,c raw histories S (especially power arrow). Gaussian comparison used only for mathematical regression reference, not actual dynamics or calibration inference.

## 1. Exact true conditional regression C/K

Let Z_t=Y_e,t omitted complex mode, S=(Y_b,Y_c) entire five-frame movie. Drive sign inversion composed with translation fixes b,c and flips e. Thus under M, E[Z_t|S]=0 exactly for every t (noise equivariant). Write A0=Re(Z2 A2), A2=−Y_b,2 barY_c,2. O_B=Re Σ_t Z_t L_t(S) with explicit L_t from frozen weights:

    O_B=¼ Re Σ_{j=0}³ Σ_{i=0}² W_i (product of triad other two legs at j × leg i at j+1
                                   − leg i at j × other two at j+1),
    W_i=h w_i(81−2u_i)/(exp(−h u_i)−exp(−h(81−u_i))),
    u=(12,21,48), w=(−.115,−.195,−.92), triad legs (Y_e,Y_b,barY_c).

Collect every term whose omitted leg is at t; L_t is signed weighted product of its two visible legs at their assigned times. Then using Re products,

    P_S(A0 O_B)=½ Re Σ_t [A2 barL_t C_{2t}(S)+A2 L_t K_{2t}(S)],
    C_{2t}=E[Z2 barZt|S], K_{2t}=E[Z2 Zt|S].

This is **exact actual nonGaussian conditional covariance and pseudocovariance**, no independence between latent observed modes assumed. Omitted sensor noise independent of S adds exactly ν_e δ_{2t} to C; circular noise adds zero to K. Conditional mean zero already exact but does not imply K=0 or C constant.

Comparison Gaussian q_e,q_b,q_c=(11.974,20.974,47.974) gives C^G_{2t}=exp(−q_e h|t−2|)/q_e+ν_e δ_{2t}, K^G=0 independent of S. Let

    U_G(S)=½ Re Σ A2 barL_t C^G_{2t},
    R_cond(S)=½ Re Σ [A2 barL_t(C−C^G)+A2 L_t K].

For any retained test W, actual E_M[A0 O_B W]=E_M[U_G W]+E_M[R_cond W]. The two latter expectations are specific smallest signed C/K residual target; E_M[U_G W] depends on actual low multi-time law, not comparison OU. A useful bounded test sign(U_G) gives surrogate cross ≥ E_M|U_G|−E_M|R_cond|; W=U_G (unbounded) gives E U_G² plus signed covariance error, with L2 fee. These may be mathematically natural but no protected actual residual/low moments available. Raw power W below gives simple predeclared physical contrast.

## 2. Exact rational Gaussian comparison cross sign

Use original detector complex variance decimals (e,b,c)=(.0007476619160650642,.00043839161449976796,.0002236587457687685). Comparison covariance across five frames =exp(−q_i h|j−k|)/q_i+ν_i δ_jk; independent modes, circular Wick pair rule. `regression_wick.py` computes exact rational intervals for all original 10 pairs W_ij=S_b(i) S_c(j)−S_c(i) S_b(j), and predeclared average of four adjacent pairs. Also Gaussian-centered versions f_b=S_b−(1/q_b+ν_b), f_c analog, W_ij=centered cross. Exp enclosed by alternating Taylor degree60, weights interval exact. **All 10 pairs strictly positive in both versions**. Ledger `GAUSSIAN_TRIAD_POWER_CROSS.json` has exact outward rational intervals; examples:

|test|raw Eγ[A0 O_B W]|Gaussian-centered|
|---|---:|---:|
|0→1, 3→4|4.05609390060702e−9|2.420517396517972e−9|
|1→2, 2→3|6.954170253992852e−9|3.477085126996426e−9|
|0→4|1.634759653918544e−8|6.122273277014496e−9|
|four adjacent average|5.505132077299936e−9|2.948801261757199e−9|

This is the Gaussian surrogate *cross coefficient*, not actual weak response or actual conditional covariance. The centered normalization uses Gaussian means explicitly, not claim actual means same. W raw/centered test odd under reversal and sign-even; A0 sign-odd time-even, O_B sign-odd time-odd, so triple product sign-even time-even and its actual M expectation equals original fixed-positive-forward expectation. No minus drive or new time-order experiment needed for future mathematical certificate. Degree10 raw polynomial (centered also lower-degree terms). Existing archive actual Cauchy/latent projection data do not contain its protected mean or conditional C/K contracted residual; source variance upper alone cannot sign it.

## 3. Posterior regression and rigorous marginal-price barrier

Take a=α A0+e_a, c_label=β O_B+e_c. Then exact retained projection P_S(a c_label)=αβ P_S(A0 O_B)+P_S(α A0 e_c+β O_B e_a+e_a e_c). For any bounded W, absolute witness error ≤||W||∞ [|α| sqrt(D_a ε_c)+|β| sqrt(D_c ε_a)+sqrt(ε_a ε_c)] with D_a≥E A0², D_c≥E O_B², ε_i true posterior regression MSE upper. For raw unbounded W need weighted errors, not this bound. In L1 this is bound on projection itself; no conditioning changes Cauchy.

Old actual archive protected inputs: A=upper E a²=.012138028340167896, C=upper E c_label²=.0000651243470, D_a=.00006301267452531, D_c=.000005146726106940499, μ_a=lower E[a A0]=.00005155102110242128 (improved SH same midframe; r3.md), μ_c=lower E[c_label O_B]=.000011508098131048195. Choose conservative scalar gains α0=μ_a/D_a≈.8181056, β0=μ_c/D_c≈2.2360036. Marginal-certified risks ε_a=A−μ_a²/D_a≈.0120958542, ε_c=C−μ_c²/D_c≈.0000393922; normalized projection error fee ≈.00128894 for ||W||∞≤1. This vastly exceeds Gaussian surrogate raw cross scale αβ×5.505e−9 (~1.0e−8); raw vs bounded comparison only indicates severity, not a same-units sign proof.

Stronger **method barrier for any bounded W and any nonnegative scalar gains using these same marginal certificates**: normalize x=α√D_a/√A, y=β√D_c/√C, r_a=μ_a/√(D_a A)≈.0589453, r_c=μ_c/√(D_c C)≈.6285884. Certified error upper uses ε_a=A(1−2r_a x+x²), ε_c=C(1−2r_c y+y²). For x,y>0, sqrt(1−2r x+x²)≥x sqrt(1−r²) (complete square). Hence only first two generic fees already ≥

    αβ√(D_a D_c) [sqrt(1−r_a²)+sqrt(1−r_c²)] > 1.775 αβ√(D_a D_c),

while maximal surrogate signal for ||W||∞≤1 is ≤αβ√(D_a D_c). Last product residual adds more. Thus these marginal-risk **upper certificates** cannot pay ANY bounded W (including optimal low-degree orthogonal projection or sign(U_G)), regardless scalar gain optimization; not a lower bound on actual regression error. Using old improved time-averaged sign witness would certify only fraction ~.0072 of a upper norm vs midframe ~.0035; still negligible relative to needed. More generally for residual-explained fractions f_a,f_c the same fee needs sqrt(1−f_a)+sqrt(1−f_c)<1 to even have chance; with f_c≈.395, need f_a>~.9504, far beyond archived lower fraction. Additional polynomial columns might improve actual proxy but need newly protected same-parity witness vector and Gram, no such data in archive. Reweighting W alone cannot fix marginal risk budget.

## 4. Decision and minimal actual mathematical evidence

Actual sign of P_S(a c_label) along fixed b,c power not certified. A concrete new proof could obtain (i) true signed degree10 E_M[A0 O_B W] or the two conditional C/K residual contractions in §1 and true low degree8 surrogate product; AND (ii) much tighter joint posterior approximation error in this same direction, e.g. protected conditional residual product rather than marginal risks, or direct joint posterior bin/variational certificate. Archive old latent A projection shares, B separate witness moments and common pair history upper bounds do not supply these. No new physics allowed; given barrier, no more marginal optimization justified. This is a positive exact Gaussian-regression fixture but no actual critical dominance or Gate D PASS.
