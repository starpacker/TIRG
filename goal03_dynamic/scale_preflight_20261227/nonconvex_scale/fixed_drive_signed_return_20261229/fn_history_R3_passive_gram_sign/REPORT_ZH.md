# Strict sign of the true original R3 passive A closure Gram offdiagonal

**New mathematical result:** for the actual non-Gaussian original passive Gibbs law (R3, r=u=D=1,H=0, physical K=9|k|², 123 retained real modes), let a=(1,0,0), b=(1,1,0), c=(1,2,0). Then
    **E_μ Re(X_a X_c bar X_b²) < −10^-8.**
This is a genuine true static offdiagonal in the 23-dimensional charge-2b Ritz block, not a Gaussian reference sign, not an active stationary moment and not a fixed-gap weak arrow. No physical integration. Combined independent passive Schur-power proof of root and exact charge-specific fourth IBP with Wick graph norm ledger.

## 1. Exact complex Fourier IBP, no density-ball loss on leading sign
Use same frozen comparator γ mass m=5/2 from prior actual R3 Ritz packet. s_i=(K_i+m)^−1, σ²=Σ s_i, d=1−m+σ²/2>0. Centered true tilt W=(∫:φ⁴:)/24+(d/2):Z:, μ/γ=e^-W/Zrel. Pointwise W≥−C, Zrel≥1, so true density ratio ≤e^C<9.665 (exact rational positive series below). Define derivative W_i=∂_{X_i}W=d X_-i+(1/6):φ³:_-i (complex unitary coordinate formal derivative). Metric Gaussian IBP Eγ X_j F=s_j Eγ∂_{X_-j}F. Closure X_a X_c bar X_b² is pure Wick rank4 (no internal opposite pairs), summing charges zero. Use indices i,j,k,l=−a,−c,b,b; repeated b kept as distinct derivative slots.

Repeated Gaussian IBP gives exact
    Eμ(X_a X_c bar X_b²)/(s_a s_c s_b²)
      = Eμ[e^W ∂_{ijkl} e^-W]
      = −1 + A + B − C3 + D4,
    A=Σ_4 Eμ[W_i W_jkl],
    B=Σ_3 Eμ[W_ij W_kl],
    C3=Σ_6 Eμ[W_ij W_k W_l],
    D4=Eμ[W_i W_j W_k W_l].
All derivatives actual potential difference W, no missing metric factors. W_ijkl=1 since charge sum zero and quartic factor 1/24 cancels 4!; every pair of derivative slots nonopposite, so W_ij=(φ²)_-(i+j)/2 (no quadratic constant); W_jkl=X_i. True expectation real by spatial inversion. Notice this moves exact leading −1 OUTSIDE any coarse Gaussian density error.

True coordinate Gibbs IBP: Eμ[X_i W_i]=1−(K_i+m) Eμ S_i. Root independently derived strict Witten charge-Schur intervals in tirg_actual_passive_charge_schur_moments/REPORT_ZH.md and outward LEDGER.json (SHA d60bf98950fe606f9a9a3faf99469a3c9eb3b8528e812174e5767a6ce22390f9). Same true passive model and same complex unitary metric. Exact outward P_a lower .085487219192605, P_b .048314651989238, P_c .020965391260225. Therefore
    **A ≤ .040140162865524** (upper rational from root exact ledger).
This replaces previous crude inverse-Fisher-only upper .11585165; essential improvement. Root Schur proof independently compatible: Witten A1 constant vector complement gives inverse P_i, Q vector component scalar charge j−i and parity even, genuine even BL variance 2 conv; no active moment transfer.

## 2. Remaining terms by true passive even BL and charged Gaussian Wick derivative moments
For any nonzero charge q, actual anisotropic even BL gives
    Eμ |(φ²)_q|² ≤ 2 Σ_{p+p'=q} 1/[(K_p+1)(K_p'+1)]
because true charged even mean0 and Fourier gradient covariance diagonal. Let b_q be sqrt of this bound divided by2 for W_ij norm. Pair charges are 2b (once), e=c−b (twice), hence B≥0 and
    B ≤ .3267925136880151 (read exact rational in script).
For true W_i L4, use pointwise density upper γ and exact Gaussian fourth moments, not degree3 hypercontractivity. The derivative polynomial dX+(1/6):φ³: has only Wick degrees1 and3 with nonnegative coefficients d>0. Its |·|⁴ moment is sum over 4 vertices with external fixed charges (q,−q,q,−q), vertex degrees1 or3, no self loops. Enumerate all 47 multigraphs with six possible edge bundles, multiplicity n≤3. Pairing multiplicity ∏degree! /∏n! for labeled Wick slots. For n parallel contractions between two vertices, weight convolution C_n(total momentum)=sum over n retained momenta of products s_p, with total outgoing momentum. Exact vertex charge conservation. Use spanning forest, enumerate independent edge totals (at most three in connected simple graph), solve remaining tree momenta at leaves, enforce component balance. All contributions nonnegative.

For rigor, every exact rational C_n rounded upward to integer multiples of 2^-32. Graph products and sums use Python arbitrary-precision integers (NumPy object array, no fixed-width product overflow); momentum indices small int16 and individual convolution lookup int64 safe. Exact rational pairing factors and directed integer square roots finish bounds. Independent small 3-mode dyadic covariance toy verifies multigraph count, momentum orientation and Wick normalization against full ordinary polynomial Gaussian Wick integration, equality exact (PASS). This is source-only algebra, not quadrature or sampling.

Resulting actual true L4 caps using density bound:
   ||W_a||_{4,μ} < .631221,
   ||W_b||_{4,μ} < .551465,
   ||W_c||_{4,μ} < .425406.
Conjugates have same norm. Six triple terms:
    |C3|≤ b_{2b}(w_b²+w_a w_c)+2 b_e w_b(w_a+w_c)
       ≤ .5489515878514387 display.
Four-factor term |D4|≤w_a w_c w_b²≤.08166200351297301 display.
No cancellation assumed in these last two; everything positive directed upper from exact integer/rational ledger.

## 3. Strict actual sign, exact proof guard
Combine source-dependent and independently root-certified first terms:
    A+B+|C3|+|D4| ≤ .9975462679179508 display <1.
Leading product s_a s_c s_b²≈4.35612996e−6. Code exact guard:
    s_a s_c s_b² [1−(A_upper+B_upper+|C3|_upper+|D4|_upper)] > 1/10^8.
Thus true Eμ Q < −10^-8, margin upper display −1.0688775835672527e−8. Exact rational comparison, not rounded subtraction. This is a new strict negative offdiagonal for the **actual passive** G matrix; previous Loewner inequalities alone allowed either sign. It can be combined with actual Ritz bounds as an additional static constraint. It is not enough by itself to infer finite .004 weak J² A sign: propagating current/mixed score matrices remain independently unpriced.

For context only, exact Gaussian density Taylor first two contributions Eγ Q(-W+W²/2): leading −4.3561299597e−6, second positive9.2495731193e−7. Proof first W4 cross contraction rank1; second W4² splits external four labels into two per vertex with two connecting edges, coefficient1/2 per subset; W4×W2 splits three and one with connecting single edge, coefficient d per subset. W2² no charge partition. Thus normalized second/2=.21233464577. This reference Taylor sum −3.4311726478e−6 is NOT the true sign proof; unpriced higher Taylor orders. Actual sign above comes from full fourth IBP and exact true expectation bounds.

Reproduce from this folder: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify.py > LEDGER.json. Requires root exact outward dependency ledger at relative sibling path. Exact root ledger hash recorded in JSON. Toy check included. Auxiliary comparison scans for masses 2.3–2.6 before importing Schur preserve unsuccessful coarse upper bounds; canonical proof uses comparator m=2.5 fixed previously in actual Ritz. No sign tuning of physical parameters or detector. Gate D unchanged.

## 4. Refined independent Schur iteration gives robust signed interval (stronger final result)
Replaying root tirg_actual_passive_charge_schur_moments/refine.py (dependency SHA 1472d750cc424cdf8554a8e7d85a894020707326752b98e3bae38195581add6d) inside verify.py uses exact rational returned variables, not rounded prints. Refined true upper P_i replaces one BL factor in true even covariance bound Var((φ²)_q)≤2Σ P_p/(K_k+r). Thus actual 2b/e quadratic derivative norm caps improve BOTH pair and triple terms, with same independently frozen Gaussian W_i fourth norms. Exact directed ledger (display):
* first sum .03788642572331505,
* positive pair .2409865192280671,
* absolute triple .47410361607696594,
* absolute quartic .08166200351297301,
* total remainder upper .8346385645413211.
Now actual negative margin >.165, not marginal near1. Lower bound from refined actual upper P_i for A_lower, B nonnegative, both triple and quartic absolute. Exact directed rational guards prove the robust final interval
    **−6.8×10^-6 < E_μ Re(X_a X_c bar X_b²) < −7×10^-7.**
Numerical displays of tighter bound endpoints −6.70715575827705e−6 and −7.203359031792568e−7. This supersedes the weaker sign-only −10^-8 certificate but preserves it separately in JSON. No use of actual active density, no physical integration, no finite-h arrow claim.
