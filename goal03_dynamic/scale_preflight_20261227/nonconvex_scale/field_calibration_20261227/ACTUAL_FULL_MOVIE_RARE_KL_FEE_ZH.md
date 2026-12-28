# 原五帧 .004 完整观察 KL 的严格 rare-path 上端费用
上一阶段已用 true radial generator 给整段 T=.016 的 path exceedance fee。此处进一步支付完整 noisy KL upper 的 **rare global-field component**，而非把有号 lower leakage 等同 KL upper。实际同一五帧、实际独立 Gaussian detector、实际 stationary forward/reverse latent laws，R3–R6 physical parameter package；不新增数据或打开确认。

令 E={sup_{0≤s≤T} Z_s/R≤a} 为 reversal-invariant latent global-field path gate, ε=P(E^c)=Q(E^c)。Observed movie laws P_Y,Q_Y 是相同权重的 mixtures (1−ε)P_{Y|E}+εP_{Y|E^c}, reverse 同理。joint convexity of KL gives
 I_Y≤ (1−ε) KL(P_{Y|E}||Q_{Y|E}) + ε KL(P_{Y|E^c}||Q_{Y|E^c}).
第一项为真实 gated typical **full** noisy density upper，仍未付款；第二项可以严格且便宜地付，不需要 rare detector density denominator pointwise bounds。

## 1. Rare component exact physical coupling
以真实 forward latent path X conditional E^c 与自身时间反向 ΘX 组成 coupling；其后者 law exactly true reverse conditional E^c。原五帧 Gaussian observations at each frame have same covariance Γ。共同 latent coupling 的 joint Gaussian conditional KL 与 data processing:
 ε KL(P_{Y|E^c}||Q_{Y|E^c})
 ≤ ½ Σ_(i=0)^4 E[1_{E^c}||Γ^-1/2 C(X_ih−X_(4−i)h)||²]
 ≤ 2 Σ_i E[1_{E^c}||Γ^-1/2 C X_ih||²].
原 physical orthonormal Fourier camera pairs (different geometry same shell detector variances)，||Γ^-1/2 C X||²≤ Z/n_min；fixed engineering detector n_min≈.00022365875, use rational lower .000223 (not altered noise). With arbitrary correlation between event E^c and sampled field:
 E[1_{E^c} Z_i]≤R[a ε+E(z_i−a)_+].
真 stationary radial density theorem yields
 E(z−a)_+≤exp[−γR³(a²−400)]/(2aγR³)²,
since z²−400≥a²−400+2a(z−a). Thus with strict whole-path ε upper from previous ledger:
 **I_rare ≤ (10R/n_min){ a ε_upper + exp[−γR³(a²−400)]/(2aγR³)² }.**
No Cauchy/√ε loss; actual latent time reversal ensures coupling authorized by model, no simulated movie.

## 2. Exact numbers and separation from lower endpoint
The earlier a=23 is useful for signed lower leakage at R3, but not enough for full KL upper: its rare KL upper ≈7709.52 μnat, far larger than target. Choose a=25 solely as a fixed analytic tail cutoff **for upper decomposition** (not altering original detector or acceptance threshold; no tuning to observed contrast). Rational certified values:
| R | a=24 upper μnat | a=25 upper μnat |
|---|---:|---:|
|3|4.250187|0.001696633|
|4|5.588487e−17|4.640264e−25|
|5|1.077473e−44|1.709192e−60|
|6|5.090355e−86|2.466641e−113|
Recompute via typical_path_kl_tail_fee.py and TYPICAL_PATH_KL_TAIL_FEE.json; reciprocal finite positive Taylor exp sum exact rational upper, directed displayed rounding. R6 only parameter envelope as previously.

This rigorously pays the global-field rare path KL upper to <0.002 μnat even at R3. It **does not** prove the remaining gated typical latent path conditional noisy likelihood ratio upper, does not exclude atypical low camera modes inside radial a=25, and does not establish I_A<I_B or any new exponent. Need actual typical component upper via physical coupled signed density kernel/projection and finite lag. No new samples. Gate D NOT PASS.
