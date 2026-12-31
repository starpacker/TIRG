# R140 — 显式非临界窗进一步扩至 β≤1/1000 的独立延迟标记复核

独立协作 [f91348335235a5e9decd0459f64c36d92f74d866](https://github.com/starpacker/TIRG/commit/f91348335235a5e9decd0459f64c36d92f74d866) 新增 [DELAY_ZH.md](https://github.com/starpacker/TIRG/blob/f91348335235a5e9decd0459f64c36d92f74d866/final_20261231/ANALYTIC_ASSIST/moving_coercivity/DELAY_ZH.md)：原三维、零外场、fixed physical drive、尖球条件保持不变，充分盒长 R≥10⁶ 时
    0≤β=−τ≤.001 ⇒ C_LS<1200, V Var(X_i)<2400.
真实 centered L² 物理衰减率 ≥1/2400。前 R139 的显式保证值扩大1.8倍，LS上端3/2改善。仍未覆盖 .15625 或 .234；Gate D 冻结未变，不以此声称真实移动临界点全部排除。

独立核查改进的数学机制：
- 以前末端 entropy tilt 的选点可能集中在短时高势区，现加均匀随机长度 a'≤T 的实际 tilted path 数学表示；middle mark 与 future mark 各有独立条件抽选。对中间 mark 之前的边缘，实际 tilt 为 F_{t+a'}；选点/entropy transport 的旧式可用，future trajectory 不把撤控制后的原噪声向后延续。
- 固定长 h+T tilted trajectory 的尾段边缘确为 h+a' 的 tilted 轨迹。future mark 保留同一真实终态，a' 积分只是平移 field evaluation window，故四次预算系数 h f2/T，而不是错误地假定标记对过去独立。
- future 首达时刻相对于真实正向滤过适应，可用停止 Itô 等距；past 不做反向 optional stopping。比值权重 sqrt(p_i)/|u_i|≤L 在估计中消掉场依赖选点信息；切向 Brownian IBP 仍只在 middle mark 条件下使用。
- 在相对速度下降未超 δ=.70 的区间，future |w|≥(1−r_+)|u|/e，且 sqrt(p(cu))≥c sqrt(p(u))。将 (1−r_−−ε)p 的不等式乘 (1−r_+)/e 后，差值项中的 sqrt(p_i) 严格可转成 sqrt(future mark probability)，从而把四次势成本摊开到长 T；不存在先选择有利噪声再做独立假设。
- 数值矛盾保留热噪声点值 overlap 下界 .836，终端 Hessian/tangent metric 能量及径向核整数格误差均独立外包。

从原不可变 ref 精确读出 check_delay.py 和新版 check_volume.py，独立复跑 result：
    retained fraction >.7443381;
    overlap upper <.828502 <.836;
    C<1200 for 0≤β≤1/1000;
    all original and additional grid bounds PASS for R≥10⁶.
序列源码 SHA 和 stdout 见 replay.txt。此为数学结构关键步骤与算术独立复核，而非替代全面第三方审稿。

基于这个更新，R131–138 的真体积一致谱、物理时钟和 response，及实际长波 noisy KL 的定量衰减结论适用到整个 0≤β≤.001 的显式区间。原深候选 β=.15625,.234 分别仍是 156.25 与234 倍；不能降低 D 原门槛或将此保证值当临界位置。