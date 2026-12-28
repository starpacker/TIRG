# 固定观测预算：真实电影的角向谱截断与物理共振选择
2026-12-28。与独立协作者 main/boxes.md 的一般读出分箱互补；以下直接利用原 A/B 实际 Fourier 几何和相同 Gaussian detector。没有新增物理采样；不证明 K_*²/(1+B_*)=ξ^{o(1)}。目标是明确哪些高阶角向方向可以排除，余下为何仍需真实动力学。

## 1. 精确 translation quotient（五帧全信息保持）
A modes a,b,c=2b−a，B modes a,b,d=a+b；真实连续稳态和独立圆噪声 translation equivariant。电影各时刻的 global translation 作用给每个复模式乘 e^{ik·θ}；在 xy 平面 a,b 的整数行列式为1，两个相位自由。选中帧 t0，忽略零概率的 Y_{a,0}Y_{b,0}=0（独立 Gaussian noise）。分别设 u_a=Y_{a,0}/|Y_{a,0}|,u_b=Y_{b,0}/|Y_{b,0}|。对每一帧定义
 A: (ar u_a Y_{a,t}, ar u_b Y_{b,t}, u_a ar u_b² Y_{c,t});
 B: (ar u_a Y_{a,t}, ar u_b Y_{b,t}, ar u_a ar u_b Y_{d,t}).
这是对真实 translation orbit 的唯一代表（a,b 中帧幅为非负实），对五帧倒序 commute，中帧不变。真实正反电影和正负驱动均 invariant；其 Radon–Nikodym 条件比只依赖 quotient。因此方向 KL、posterior² H、驱动/方向混合 posterior 都通过此 map 精确保留。两台相机共有相同 quotient a,b 历史，第三模 relative phase 与幅度/时间响应是实际增量；不是增加读头。可选一组不改变预算的 exact phase-invariant coordinates，减少两实相位自由。

在原 Fourier 角向展开，translation invariance 使 sum_t n_{k,t} k=0。令 N_k=sum_t n_{k,t}。A 则 (N_a,N_b,N_c)=m(1,−2,1)，B 则 (N_a,N_b,N_d)=m(1,1,−1)。角向非平凡 winding 最小阶分别4和3；m=0 中性功率/相对时间相位方向仍可不可逆，不能把它们删掉。更高 m 和同一 m 下跨时刻 harmonics 均需真实价。

## 2. 一般真实 latent law + Gaussian detector 的角向 Fourier 尾
将每个复 detector 坐标除以其实际噪声标准差（complex variance normalization），写 z_j=r_j e^{iθ_j}, x_j=R_j e^{iφ_j}；j=1,...,15。一切 latent law 可关联，noise 独立圆。任意方向/驱动符号 λ∈{−1,+1} 的 signed density d(z)=E[λ ∏π^{-1}exp(−|z_j−x_j|²)]。固定 r，d 是 θ 的整个函数；按 θ_j→θ_j+i s_j，小心选符号以衰减 Fourier mode n_j。因
 -r²−R²+2rR cos(θ−φ)cosh s≤r² sinh² s
（对 R 完全平方），对任意实 s≥0 exact
 |d_n(r)| ≤ π^{-15} exp(−s Σ|n_j|+sinh²(s) Σ r_j²).
无需 latent independence、Gaussian hidden physics或任何 weak g。对 |r_j|≤M_j 的 typical core，N=Σ|n_j| 超 N0 的角向尾经 Parseval和计数 ≤C(s,d,M) poly(N0)e^{−2s N0}。常数只依赖 detector noise units 下 core radii、非物理体积。如果同预算相对 SNR uniformly bounded、固定幅度窗口，并且 true full posterior 有 finite power exponent，那么 N0=c log ξ（c 足够大）使这部分绝对 L² 忽略到任意指定幂精度；角向需要的模式数至多 polylog ξ。若 core M growing，需明确上述 exp(sinh² s ΣM²) 代价，不自动宣称 uniform。

在固定 core，用 m(z)=E[∏ π^{-1}exp(−|z_j−x_j|²)] 为 time-symmetric或四律混合，Jensen 给 m(z)≥π^{-15}exp(−2Σr_j²−2ΣE|x_j|²)。若 matched SNR 确保 latent normalized second moments 有统一上界，则 core 的真实 posterior error ∫(d−d_{≤N0})²/m 也受上述 exponential tail 常数控制。这里使用实际 latent mode 的二矩，不假定其分布。如果二矩仅 subpower 非 bounded，指数下端可能失用；若 core 随 ξ 扩大，另付其价。和旧 Gaussian binning theorem 一致，但显式排除了固定 typical core 内超 log ξ winding 的较强方向。

## 3. 还需哪些实际物理机制
这个约化允许最强方向随着 scale 转动，并将角向障碍缩至 polylog 数量的 charge-compatible basis。它没有证明最低共振 m=1 必定主导：A 的 m=0 时间相位/功率，m≥2 的有限 harmonics 及其 radial envelopes 都可能贡献额外幂；整个 core 外的 KL/后验尾需要实际支付。要获得 ξ^{o(1)} 比率，必须对这些 remaining harmonics 的 signed physical coefficients 给真实相对统一界并对 B 的两种 physical probes 下端付款，或利用协作者 strongest-event 定理。原 R3 已证同一 c 帧距投影 >54%，D3 projected sign 正，协作者同期进一步证 >73.81% 与 D5 主导；都只在一个真实有限盒。不得将 Fourier selection rule 当作 fixed-drive 3D RG closure。Gate D 保持未过。

## 4. 从固定 typical core 扩展到 subpower moment 家族（严格对角论证）
若独立证明同一物理归一白化的真实电影在每个固定阶都有 E||Y||^k≤ξ^{o(1)}（协作者分箱的条件，当前 actual critical family 未证），无需额外假设 uniform exponential tails 即可扩展**角向高阶截断**。对每个整数 n 选足够晚的单调阈值，使 k=n² 及 k=2 的矩上界均≤ξ^{1/n}；令 n(ξ)逐段增加且趋∞，R=ξ^{1/n(ξ)}。Markov 给 P(||Y||>R)≤ξ^{1/n−n}，而 |posterior|≤1，故 H_out 超任意固定幂小。同时 E||Z||²≤E||Y||²≤R²（独立零均噪声），在 ||y||≤R 有真实 Jensen denominator m≥π^-15 exp(−4R²)（complex variance convention）。
取 contour s=1，15 个角向 Fourier indices 的 ∑_{||n||_1>N}exp(−2||n||_1)≤C exp(−N)（以指数吸收固定维数多项式计数）。Parseval与 radial volume给
    ∫_{||y||≤R} |d−d_{≤N}|²/m ≤C(1+R)^30 exp[(2 sinh²(1)+4)R²−N].
给定任意固定 p，N=ceil[(2sinh²(1)+5)R²+(p+2)log ξ] 即使此费用≤ξ^(−p+o(1))；N=ξ^{o(1)}。两个独立 translation 约束使保留 angular indices 的个数至多 C(N+1)^13=ξ^{o(1)}（由一个 a 和一个 b 的整数相位索引解出，det=1）；A/B 的 charge constraint 都成立。因而在**已证上述 moment hypothesis 的**临界家族中，不可能把额外幂次的信息藏在超出 subpower angular indices 的 winding 上。
这个证明只支付 high-angle tail；仍须给所保留的径向 envelope、m=0 与每个 angular sector 的真实 signed amplitude/实际 m-denominator 付款。m_core^-1=e^{O(R²)} 本身未必次幂，不能用于把 retained absolute coefficients 随意升级为 posterior upper。最强事件、实际 conditional source bounds 或 weighted norms 仍是必要接口。当前 original R≥4 物理白化 moment hypothesis 本身也未证。
