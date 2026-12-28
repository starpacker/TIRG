# 将真实全电影的分母/有号区间转成径向典型条件 KL upper（无需让 reference 本身满足 path gate）
延续实际原五帧 .004 Gaussian detector、真实全路径 radial rare fee、固定相机。physical ρ、model 与 data 未改。此前已严谨支付 rare-component KL；此页是 exact typical-component 转换公式，目的是使真实 stationary conditional Gaussian bridge Jensen（原 full density 的 lower）可直接用于 typical split，不要求把 reference Gaussian bridge 条件在真实 radial gate 内。

令 E={sup Z_t/R≤a} reversal-invariant latent event, ε=P(E^c)=Q(E^c)≤ε_U（真实 analytic whole-path bound）。设全 noisy movie densities p,q；rare **unnormalized** densities p_r,q_r (质量 ε)，good p_g=p−p_r,q_g=q−q_r (质量1−ε)。每个 latent movie 下 detector conditional joint Gaussian peak 同一 K_peak，故逐点
 0≤p_r,q_r≤ε_U K_peak, |p_r−q_r|≤ε_U K_peak.
（不是错误的2倍，因均 nonnegative 且不超过同一 upper。）
若真实 full density signed interval |p−q|≤U_Δ(y)，和 full reverse denominator q≥L_q(y)，在 L_q>ε_U K_peak 的任一 compact/typical mathematical region C 上 exact
 **∫_C [(p_g−q_g)²/q_g] ≤ ∫_C (U_Δ+ε_U K_peak)²/(L_q−ε_U K_peak).**
左边是 normalized good conditional χ² 在 C 上乘(1−ε)，不是原全 KL 直接替换；对于整个 y-space 才有 KL≤χ²。可进一步用 pointwise relative entropy nonnegative integrand p_g log(p_g/q_g)−p_g+q_g≤(p_g−q_g)²/q_g，因此 C 外只需支付这一 nonnegative integrand 的 upper。

真实 q(y) Jensen lower 可来自任意实际数学 Gaussian proposal/reference（conditional on old x 的 positive lower + **严格真实 stationary integration** 后才成立）。它不必让 proposal obey E，因上述 rare subtraction 已 correct。U_Δ 可来自实际四 gap 整体 signed propagation residual（不能两个巨大 absolute errors 冒充 tight）。对固定 finite R 可将 a increment 到数学足够大，使 ε_U K_peak 小于已严格给出的 compact denominator lower；rare-component KL 也随 a rapidly decays。这不是改原观测预算或 postselect 物理装置，而是 purely rigorous integration split；tightness tradeoff 为 good latent support 增大。

在 good component，white latent 30D movie ||Z||≤B=sqrt(5aR/n_min)。给定 independent whitened detector noise G∼N(0,I30)，p_E,q_E≤peak，q_E(y)≥peak exp[−(||y||+B)²/2]。若 C={||y||≤B+s}，C^c forces ||G||>s。故 outside conditional nonnegative KL integral ≤
 E[½(2B+||G||)² 1_{||G||>s}]+P(||G||>s) （−p_E可不计；q_E tail 用同 bound）
（乘(1−ε)≤1）。实际 radial cutoff plus Gaussian tail gives explicit upper; B 很粗，可能巨大，不能称 low camera standardized matched typical core。更紧的 observed gating 或 true projected moment certificate 仍待付款。

总结：此前 strict rare component upper + 此 full-to-good density interval transfer gives exact sufficient computational ledger for full five-frame KL upper；核心 real signed propagation interval 与真实 stationary reference denominator 仍未完成，未替换原固定 .004 或宣称 Gate D。
