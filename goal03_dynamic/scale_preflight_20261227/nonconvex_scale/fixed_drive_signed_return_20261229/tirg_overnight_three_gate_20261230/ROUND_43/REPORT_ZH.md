# 夜间并行轮 43：实际热背景必须动态保留；高→低因果反馈代价与非静态 high cut 的严格传递定理

**Gate D OPEN。** 0 新物理积分。本轮改走 ROUND42 排除固定 cube 无低背景后的真实动态路线：不再假设 low cube 静止、与 high 独立，或实际 conditional stationary law 接近 frozen clamped Gibbs/active reference。把真正的 high→low 因果反馈代价精确化为路径 KL；付出这一代价即可对实际含热背景的高场条件力做严格的有限时传递。原系统、物理驱动、cutoff、相机或验收不改变，cut 仅为数学比较器。

## 1. 固定低 cube 也不是静止的

ROUND42 terminal conditional score 给定任意初始真实状态 X0，其 averaged Fisher in mode k≤1：
  F_k(T)/V ≤ K_T(k)=[9k+1.285+(9k+1.315)coth((9k+1.315)T)]/2.
conditional Cramer–Rao 和 total covariance:
  E||L_T−L_0||² ≥ E tr Cov(L_T|X0)
          ≥ (1/V) Σ_{j∈low} K_T(k_j)^−1.
排除零模后固定 cube β，k_max=3β²，d_R/V→8β³；K_T monotone k（x coth xT increasing）：
  **liminf E||L_T−L_0||² ≥ 8β³/K_T(3β²)>0**
任意固定 physical T>0。保守数值：
| β | T=.1 | T=.5 | T=1 | T=2 |
|---:|---:|---:|---:|---:|
|.218|.01295|.02968|.03190|.03208|
|.30|.03046|.05653|.05787|.05790|
即使知道完整原初始场，固定低 cube 仍有不可预测热运动；它不能被整体当作趋于静态的临界单标签。并不排除 cube 内更小的 critical soft subblock 有慢化。

## 1/3. Exact actual causal high→low transfer entropy: 真正 cut feedback，而不冻结低场

在有限 R 原模型写 X=(ell,H) 为正交 Fourier split，dX=b(X)dt+sqrt(2/V)dW，W_L,W_H 独立；ell 可为固定 low cube。真实 stationary joint path law P，P_L 为其真实低路径边际，定义 actual low filtration drift
  g_t(ell_[0,t])=E_P[b_L(X_t)|F_t^L].
真实低过程在自己 filtration 中是 drift g_t+innovation Brownian（conditional projection + Levy characterization）。构造**纯数学** feed-forward cut path law Q：
1. 取真实 initial joint μ(ell0,H0)；
2. 在给定 ell0 下抽取整个真实 P_L path，独立于 H0 的条件剩余随机性；
3. 用该 low path 作为 time-dependent deterministic input，high 用独立新 Brownian、从 H0 开始，保持原真实 b_H(ell_t,H_t)。
Q_L=P_L 精确。它不是把真实低 dynamics 改成近似 Markov g(ell)，也不是 static clamping。定义
  T_L(T)=(V/4)∫_0^T E_P||b_L(X_t)−g_t||² dt.
则 **D(P_[0,T] || Q_[0,T]) = T_L(T)**.                  (1)
证明：以同 initial μ 的 independent Brownian joint path law W 为参考。有限 R 对局部化 compact state，标准 drift likelihood 精确，原过程无爆炸且 stationary b² finite，给定任意连续 bounded low path 的 high deterministic input drift 亦由 common metric / dissipativity 无爆炸。逐 compact stopping 扩张得全路径局部 likelihood 一致；原 P、W 与 Q 的有限时 laws 相互绝对连续（低 marginal P_L 亦由 projection 保持）。g_t 由低自己的 likelihood martingale representation 得到，E∫||g_t||² finite via Jensen，所以三个 log likelihood 的期望可用 Itô isometry 及 localization 支付。W→Q likelihood = low marginal path likelihood times high conditional drift likelihood（给定 low path,H0，独立 high noise）。在真 P 下取期望，high drift 项与 W→P 完全相同而抵消；low cross E b_L·g_t=E||g_t||²。故正是 (V/4)∫(E||b_L||²−E||g_t||²). 不使用假设独立的高静态 density、Novikov polynomial 全局指数矩，或把低 drift 固定成单时刻 g。

另一 exact decomposition，由 path KL chain：
  T_L(T)= I_P(H0;ell_(0,T] |ell0)
        + E_P D(P(H_(0,T]|H0,ell_[0,T]) || Q(H_(0,T]|H0,ell_[0,T])).
两项均≥0。第二项衡量 actual high Brownian history 被 low endogenous feedback 条件化造成的 distortion；第一项是 initial hidden label 对后续 low path 的信息。此 partition 保留全过去 low history，因而
  T_L(T) ≤ T D_L/4, D_L=V E||b_L−E[b_L|ell]||²,
但一般不等号；真实过去的 low observations 可降低 hidden drift residual。也与 time reversal entropy 不是同一量（即使 reversible full diffusion，该因果 predictive transfer 仍可正）。

## 1. Exact high causal path-cut transport, no assumption of static or small thermal background

取 ROUND40/41 已证 uniform high common metric M, κ_H>0（数学 cube .218≤β≤.30）。对每条给定 deterministic input ell_[0,t] 和 initial H0，Q high terminal law 对 Cameron–Martin noise shift 的 L² output Lipschitz ≤ C/sqrt V independent t：same metric contraction 与 forced difference Duhamel 给
  ||δH_t||_M ≤ sqrt(2/V)∫ e^(−κ_H(t−s)) ||dot h_s||_M ds.
Gaussian T2 transfer ⇒ terminal conditional Q law satisfies T2(C/V), independent of the low history (not require its small amplitude). Chain rule, endpoint projection and (1):
  **E_P W2²[P(H_t|H0,ell_[0,t]), Q(H_t|H0,ell_[0,t])]
       ≤ (C/V) T_L(t).**                                           (2)
实际 H0 may be correlated with the entire low path under P; this is already counted by (1), so not incorrectly assumed independent.

Define a second cut terminal Q^0(H_t|ell_[0,t]) by starting deterministic high 0 and using independent high noise. Same-noise metric forgetting:
  W2²(Q(H_t|H0,ell), Q^0(H_t|ell))
       ≤ C e^(−2κ_H t)||H0||².
Average actual H0 and combine:
  **E_P W2²[P(H_t|ell_[0,t]), Q^0(H_t|ell_[0,t])]
       ≤ C[T_L(t)/V + exp(−2κ_H t)].**                              (3)
This result alone holds for every bounded L²-Lipschitz observable, and after genuine moment control below for the actual cubic mean force. It does not claim joint Kullback–Leibler T_L/V tends to zero; that is a specific unknown feedback cost of actual path.

### Time-averaged quartic moment of the dynamic cut, avoiding spurious uniform pointwise local L6

For actual stationary low path ell_t, cube projector bounded L4 uniformly as ROUND26, so E||ell_t||4⁴≤C and fixed moments. Choose high reference Y0 at homogeneous complement 0 from stationary law, driven by same independent high noise as Q^0, and w=H^0−Y0,v=Mw,s=.24. X_b=ell+Y0. High secant proof of ROUND41 retains both weights, since pointwise
  ∫_0^1 (X_b+u w)^2 du ≥ (X_b²+w²)/24
(min eigen of [[1,.5],[.5,1/3]] greater than 1/24), and ||wv||₂≥(1−3s)||v||4². Exact drive increment evaluated at Y0:
  −P_H(3X_b² ell−3X_b ell²+ell³)/18
    +aP_H(2DY0·D ell+|D ell|²).
Pair with v. First two cubic terms controlled by retained ||X_b v||₂² and Young:
 |<v,X_b² ell>|≤||X_b v||₂||X_b ell||₂,
 |<v,X_b ell²>|≤||X_b v||₂||ell||4².
ell³ against v quartic retained. Gradient terms by original smooth band L4 derivative bound and linear restoring term. Because ||w||4≤C||v||4, differential inequality
  d||w||_M²/dt + c||w||_M² + c||w||4⁴
        ≤ C[(1+||Y0||4²)||ell||4² + ||ell||4⁴].
The actual Y0 is stationary with uniform Q moment (ROUND28/41); expectation RHS bounded by Cauchy and actual ell Q. Hence uniformly t≥0:
  E||H_t^0||²≤C, E∫_t^(t+1)||H_s^0||4⁴ ds≤C.
No derivative of the actual ell path is invoked; noise cancellation in high comparison sufficient. No false assumption uniform local L6 of either original field. High path pullback from −∞ also exists by contraction, giving stationary-in-time causal response to two-sided actual ell trajectory when needed.

### Actual physically crucial q-force is paid with the same transfer cost

F(X)=t_actual q−∫X³/18+a∫|DX|² (original b_q). For two fields with same ell,
 |F(X)−F(X')|≤ C||X−X'||₂[1+||X||4²+||X'||4²+||DX||₂+||DX'||₂],
using Cauchy cubic difference and band≤1. Time averaged true actual Q and above dynamic cut Q yield by (3), measurable conditional transport and Cauchy:
  **| E_P∫_T^(T+1) F(X_t)dt
       − E_{ell~P_L,cut}∫_T^(T+1) F(ell_t+H_t^0)dt |
      ≤ C[sqrt(T_L(T+1)/V) + exp(−κ_H T)].**                        (4)
True actual stationary expectation left first term =0. Same bound for a bounded label f of the whole low past up to each t, |f|≤1 (condition on low path in (3)). Thus if a candidate actually verifies T_L(T+1)=o(V) for every fixed T, then after R→∞ then T→∞ the true causal high force expectation tracks actual low histories, **retaining all thermal low motion**, no requirement ell spatial L4→0 or static conditional high relative entropy o(V). Conversely, any strict nonzero limiting mean force for this causal reference on true low histories would require extensive causal transfer T_L(T+1)≥cV at sufficiently large fixed T. This is a tighter, different obstruction than ROUND41 static reference. To finish Gate1 must show the nonhomogeneous time-dependent even source sign on true low path ensemble or bound the genuine causal transfer, not use old homogeneous positive source blindly.

## 2/3. Consequence for original movie extra channels and proper interpretation

(1) also applies to a split with the two original shared camera latent mode pairs as L; common metric (2) then is NOT established (retained complement includes arbitrarily soft modes). Still true path D(P||Q)=T_L holds without contraction. For any original Gaussian observation of same joint law, data processing gives D(P_C||Q_C)≤T_L. If observing only L, their movie laws are equal, **so the cut does not remove the low camera arrow**; low paths deliberately retain original same law and any genuine time asymmetry already in L.

For C=shared S plus extra E, original noisy movie forward/reverse p^±, reference q^± (same reversal). p_S^±=q_S^±. For H²=1−affinity, exact conditional extra Hellinger
  H²(p_C^+,p_C^−)−H²(p_S^+,p_S^−)
     =∫ sqrt(p_S^+p_S^−) H²(p_{E|S}^+,p_{E|S}^−).
This is squared Hilbert norm of difference of conditional root densities under geometric shared weight, divided by 2. Triangle + Cauchy, H²≤1 and conditional D(p_C^±||q_C^±)≤T_L:
  |sqrt(extra_H(p))−sqrt(extra_H(q))| ≤ 2 (T_L/2)^(1/4).
Under additionally bounded common likelihood ratio on central typical region, stronger sqrt(T_L) plus explicit tail by weighted probability; no such rate asserted here. It is a rigorous directed-transfer sensitivity bound for the true common-subtracted camera reversal contrast, not an estimate of T_L or a claim of strict IA<IB. In particular to use this for small arrows one must control T_L on actual frame scale or its observed contraction, rather than assume hidden fast high currents irrelevant.

**结论**：整体低 cube 不是静态软标签；真正 low history causal cut 与 actual conditional high 的 transport/force transfer 现在有 exact KL budget，允许把有限热背景完整保留。原正源在真实 low histories 下的符号、actual criticality、same-family full frozen KL/Jp/clock 仍 OPEN。Gate D 未通过，确认集未开，0 新 physical integration。
