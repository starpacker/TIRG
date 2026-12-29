# Actual R3 common-tensor first passive residual: exact Gaussian signed reference and Ward source reduction

Original R3 shifted physical tangent, passive analytic comparator γ at K+2.5, actual tensor residual R=μN2+μsN1+μνN0. N0^(1) is the selected first interaction Fréchet coefficient from fn_history_R3_A_r0_peano/TENSOR_N1_ROWS.json; no claim N0 at true interaction equals that polynomial. N1γ,N2γ from fn_field_R3_A_r1_peano. No new physical samples, no git.

## 1. Explicit νhat N0^(1) Gaussian coefficient

νhat=centered(.5s_T²+η_C), s_T exact cubic/linear, η_C explicit neutral quartic Wick correction. N0^(1) represents 42 orbit-total coefficients (40 rank4, 2 rank2); matching source norm uses division by cubic orbit cardinality. Exact Gaussian mean computed by extracting only rank2/4 target coefficients of s_T². For target external roots split into two multisets a,b, and r contracted roots κ, the first factor roots a+κ, second b−κ, contraction multiplicity ∏_k binom(a_k+κ_k,κ_k)binom(b_-k+κ_k,κ_k)κ_k!, multiplied by ∏s_k^κ_k. Neutral charge fixes sum κ, r≤2 for nonconstant targets. Sum unique external multiset partitions (ordered source factors), exact rational. Independent contraction expansion of s_T N0^(1) and matching with s_T gives the same exact score-square mean.

    Eγ[.5s_T² N0^(1)] = −.0018715147891344996
    Eγ[η_C N0^(1)] = −.00015130246508237728
    Eγ[νhat N0^(1)] = **−.002022817254216877**.

γ-mean N0^(1)=0, so γ/μ centering of ν does not alter this Gaussian mean. Exact N0^(1) sdγ .0002708969244 reproduced. This is the first passive correction only, not actual signed tensor R.

Exact γ-centered νhat rank energies after combining η_C and square (rank2,4) and uncontracted tensor product norm (rank6) are 1014.6136748492, 8040.4309230847, 7377.8932604513, so **||νhat_centeredγ||₂≤128.191021**. Direct true centered covariance comparison ≤9.665×128.191021×.000270896925<.3357 (no sign). For variance of product, exact s_T N0^(1) rank energies 1.053400673e−8,6.109120876e−7,2.855407960e−6,7.156657473e−6 at ranks1,3,5,7. Use sequential Wick product formula and orthogonal degree squares for remaining multiplication by s_T and η_C: **sdγ[νhat_centeredγ N0^(1)]<.600894**. This improves crude product norm 4.7845, but density χ² fee still too large for sign (including unknown μ centering). Thus direct νhat multiplication is not the best route.

Uncontracted product exact norm identity used by product_first.py and nu_ranks.py: for real Gaussian kernels F_n,G_m, (n+m)!||sym(F_n⊗G_m)||² equals sum over r of squared unsym external Wick contraction coefficient matrices, each weighted by ∏m_i! s_i^m_i for the two separate external multisets. Follows sym tensor shuffle count n!m! binom(n,r)binom(m,r)||F_n⊗_r G_m||² and exact cross contraction multiplicity. This avoids explicit top-degree graph.

## 2. Better exact stationary Ward move (root suggestion)

Let v_c=Aγ^-1 N0^(1), Aμ=Aγ+D, physical shifted B=V·∇. True stationary second-density equation Aμν=δμ(sV) gives
    μ(ν N0^(1)) = μ(ν Aμ v_c)−μ(ν Dv_c)=μ(s Bv_c)−μ(ν Dv_c).
This is exact for selected v_c, no expansion approximation. Existing exact sdγ(Dv_c)=.000021524727 upper; actual covariance price can use true total ν norm rather than unknown sign of νhat product. Replace joint reference by K=N2γ+s_T(N1γ+B v_c), then remaining true dynamics are μ(N2−N2γ), μ s(N1−N1γ), μν(N0−N0^(1)), μ(s−s_T)(N1γ+Bvc), and −μνDv_c. No claim these already paid.

Using exact Bword polynomial and orbit-average total coefficient convention,
    sdγ(Bv_c)=.000596121456443,
    sdγ(N1γ+Bv_c)=.007181934167384,
    Eγ[s_T Bv_c]=−.002022171826080924,
    **Eγ K=−.002069314740961134**.
Bvc has rank1/3/5 orbit counts 1/35/2070; full uncontracted rank8 graph is computationally large and brute expansion was stopped (not a numerical result). Instead combine all rank1/3 Bvc with N1γ exactly before Wick multiplication and add N2γ; exact low component mean equals full K mean (rank5 times s_T cannot contribute constant) and sd .07097498565878. Rank5 Bvc product generic chaos contraction cap .055130224, combine output rank by rank with exact low component: **sdγ K<.123053761**. More targeted charge-resolved rank5 contraction bound in ward_ranked.py if completed; not assumed here. The earlier generic whole Bvc product gave .165033751, so split materially improves. These bounds still require actual N1/N2/N0 remainder and true density transfer; they do not exclude frozen h=.004 cancellation outright.

Source-only scripts and JSON/logs in this folder; no physical trajectory or confirmation. Gate D unchanged.

## 3. Final charge-group improvement of rank5 product (completed)

For each homogeneous invariant source S_n and B_m, index contracted multiset κ (size r) and remaining roots a with coefficient multiplied by ∏binom(total multiplicity, contracted multiplicity). Let U_κ and V_-κ be squared weighted norms of these external groups (Wick monomial norm). The unsym contraction matrix coefficient is sum over κ of rank-one terms weighted by Wick norm(κ). Different Σκ give different retained charges in each separate external group; their squared matrix norms are orthogonal. Thus its weighted squared norm ≤
    Σ_{q} (Σ_{κ:charge=q} norm(κ)√(U_κ V_-κ))².
For symmetrized contracted result multiply by binom(n+m−2r,n−r) to bound squared norm. For uncontracted top product norm use exact shuffle identity in §1 with these unsym upper bounds for r≥1; r=0 exact product of input norms. This captures charge constraints without explicit rank8 expansion. For Bvc orbit-total coefficients, compute each representative contracted multiset contribution from coefficient v/|orb(w)|, then distribute to each κ-image with multiplicity |orb(w)|/|orb(κ)|; sum over all distinct contracted submultisets of representative w. This is exact group averaging including stabilizers. Each positive norm term rounded upward to rational denominator 10^30; square-root bounds directed upward. No probabilistic estimate.

For n=3, m=5, contracted ranks r=1,2,3 have norm upper .01090181830,.00442492621,.00096685510 versus naive .04031440221,.02944147665,.00849902224. After combining output-rank norm bounds with the exact low component, **sdγ(K)<.083232731** with rank2/4/6/8 upper .006487645/.032160707/.076356470/.004580006. Exact signed mean unchanged −.002069314740961134. This is the strongest completed bound in this folder (WARD_RANKED.json), not the earlier split bound. χ² density comparator transfers mean to actual μ at fee ≤sqrt(.6181)×.083232731≈.06544, still requiring all true dynamical remainders. Reproduce ward_ranked.py; it avoids materializing the huge degree-eight Wick polynomial. No actual finite-gap sign or Gate D claim.
