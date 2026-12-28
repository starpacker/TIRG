# 原 A 的完整 KL 上界可由条件第三模输运直接付款：不依赖读出密度下界或全场 Poincaré
2026-12-28。针对真实固定驱动全部 A 响应的统一上包。数学换元与 coupling certificate，不改变原五帧或任何采集；无 physical runs。

## 1. 条件 detector 的真实信息控制
在真实正放 P 与倒放 Q 的 movie 中，令 B=(a,b) 为两台相机共享的完整 noisy 历史；C 为 A 第三模的5帧 noisy 历史。Z_C 为同模真实 latent history（已按固定 detector noise units whiten，10实维），C=Z_C+N，N 独立标准 Gaussian，在两方向下均独立于 (B,Z_C)。定义任意给定 B=b 的真实条件 latent laws μ_b^+, μ_b^-；因 noisy B 密度严格正，可以选 measurably defined conditionals。无需实际 latent density、独立模态或观测 Markov 性。

对任意条件 coupling π_b of μ_b^+,μ_b^-，两 law of C 为共同 Gaussian kernel 的 mixture。用 π_b 作为共同 mixture index，对 conditional Gaussian shift KL 应用 joint convexity/data processing：
  D(P_{C|b} || Q_{C|b}) ≤ ½ E_{π_b} ||Z_C^+−Z_C^-||².
反向同样成立。取 inf 可用 W_2²(μ_b^+,μ_b^-)，但任意真实合法 coupling 就给严格上界。因此完整原五帧方向 KL（无需小 signal/归一读出高矩）
 **I_A ≤ I_ab + ½ E_{b~P_B} W_2²(μ_b^+,μ_b^-).**
若实际 score density 尾未付款，仍可直接使用此 bound；不出现 q(y)^−1、full latent path KL 或 full field transport。只对可见 c 的整条真实历史条件于共享 noisy B 后的输运付款。不允许拿 unconditional c edge transport 替代：其边缘相同也可能 conditional coupling 完全不同。

对 equally likely direction λ=±1 的 posterior H_A=E_M E[λ|B,C]²，r_b=P(λ=+|B=b)，H_inc=H_A−H_ab。条件 mutual information 的 Bernoulli Pinsker 给
 H_inc ≤2 E_{b~M_B} [r_b KL(P_C|b||m_C|b)+(1−r_b)KL(Q_C|b||m_C|b)]
       ≤2 E_{b~M_B} r_b(1−r_b) W_2²(μ_b^+,μ_b^-).
这里最后一步用 conditional mixture convexity，两个方向 KL 各≤½W²。真实 extreme prior r→0 或1 自动减小增量费用；f conditional binning 可作为 complementary lower/upper precision。KL 上包前一式直接有效，不需把 H_inc 换回 KL。

充分条件：若原共有真实 I_ab ≤ (p_R J_R)² ξ^{o(1)}，同时能构造物理真实条件三模 coupling 使 E_{P_B} cost ≤(p_R J_R)² ξ^{o(1)}，则完整 A 所有响应方向（含非零/零 winding、任何高阶 radial、rare-tail）统一上界已付。不预定某一响应或从 I_A 定义 p_R。此为严格充分条件而非必要条件； Wasserstein 可因弱信息但运输远的 latent rearrangements 而高估。独立 p_R 和 B odd lower 仍未证。

## 2. 以实际条件正反向过程构造一个可证伪的输运费用
固定有限 R 实际 stationary diffusion L=Δ+b∇，倒放电影的真实 hidden dynamics 是 L†=Δ+b†∇，b†=−b+2∇logρ（同实际 stationary ρ）。给定共享 noisy B movie y，两个方向 latent full field path conditional on these observations 为真实 smoothing law。对 t∈(t_j,t_{j+1})，定义 h_±(t,x)=E_{x,t}^{±}[∏_{t_k>t} K_{B,k}(y_k|X_{t_k})]（future Gaussian factors）；h>0。条件 path drift
  b^+_y=b+2∇log h_+,
  b^-_y=b†+2∇log h_-.
在 t_j 有 likelihood factor 的 backward running potential 跳变，X 仍连续；initial conditional joint law proportional to ρ(x) K_{B,0} h_±(0+,x)。这只是原 path conditionalization（Doob transform），不添加实验或后验选择。在 finite R actual smooth drift 与正 h 的局部 regularity 下，若 conditioned process nonexplosive，可 localization 构造以共同 Brownian 驱动、任意合法 initial conditional coupling 的两个 full paths。若所需 joint moments 不存在则该上界可为 ∞，不会得出虚假小数。

设 Π 是原 c detector-whitened real linear readout，δ0=X^+_0−X^-_0，δb_t=b^+_y(t,X^+_t)−b^-_y(t,X^-_t)。共同 Brownian 使 Π(X^+_t−X^-_t)=Πδ0+∫_0^t Πδb_s ds。对原 t_j=j h (j=0..4) Cauchy gives exact sufficient cost
  Eπ||Z_C^+−Z_C^-||²
  ≤ 2·5 E||Πδ0||²
     +2 Σ_j t_j ∫_0^{t_j} E||Πδb_s||² ds.
t0 项也可精确不乘2，但保守式足够。π 只是法律上可选的 conditional coupling，不用 physical simulation 支付。只有 projected differences 出现在最终 cost；不假定 full-coordinate contraction/weak drive。实际 δb 含 hidden-state mismatch、真实 irreversible current b−b†=2v 和 future-likelihood conditional gradient difference。它可以利用已经证明的真实 exact parity d×B telescope 或 physical projected current, 但必须给两个条件 steering gradients 同样有号、scale-relative price。现阶段既没有 actual coupled initial third discrepancy 的临界界，也没有 actual conditional drift differences 的统一界。

## 3. 为什么这可能比增加更多矩或分箱更优先
这个路线把全 A KL 上界降到 **同一原共享 noisy 历史下、真正可见的 10 实维第三模的正倒输运**。共有 pair 的中性曲率不能丢；copula cancellation 已另证 I_A−I_B 全由 conditional dependence 差决定。若之后可用固定物理时间下的真实 conditional current/low-mode response 控制上式，就无需全 30 维 posterior 稀尾与所有角向相对误差逐个付款。若 projected conditional transport 仍由普通临界时间尺度控制而不携带独立 p_R factor，则本 sufficient route 不闭合，不能据此直接声称 Jp 错（上包可能过粗）。当前未实现 coupling、未支付真实 scale bound，不把它说成已证 physical result。Gate D NOT PASS，无新积分。
