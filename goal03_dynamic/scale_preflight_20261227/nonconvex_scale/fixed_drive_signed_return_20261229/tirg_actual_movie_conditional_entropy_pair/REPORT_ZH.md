# 原五帧条件高 pair：读片附加熵是稀有质量 × 对数，分离真实主动基底

承接 d20da71 的 clipped high-pair 真实主动条件均值估计，以及 Agent3 kl/tail.md 的条件 Gaussian movie 读出。此前只将低状态 L 条件化；此处允许再条件化**同一个原始五帧 Y**，并直接对 w(Y)² 等目标稀有权定价。物理驱动、相机、读数和采样均不变。

## 1. 同一真实读片不能带来广延的新增条件熵

固定一个实际正向稳态分支（或已合法的真实等权物理符号混合），在原有限电影的固定切点取隐藏 (L,H)。L 可以是原系统数学 low block 状态，H 为相应 high；读数 Y=X_obs+N，其中 X_obs 是实际潜场五帧白化信号，N 标准独立 Gaussian。L 不含该 detector noise。整片维数 d 固定。给定 L，真实 Y density p_L(y)，记 c=(2π)^(-d/2)，S_L(y)=−log(p_L(y)/c)≥0。

在给定 L 的完整真实潜在 trajectory 上条件于 Y，会用 likelihood exp(−|Y−X_obs|²/2) 倾斜。故相对于不读 Y 的真实 pathway，
    D(P_path|L,Y || P_path|L)
       = S_L(Y)−(1/2) E[|Y−X_obs|² |L,Y] ≤ S_L(Y).
将 path 投影到 H（同一个 cut）后数据处理给
    **D(ρ_H|L,Y || ρ_H|L)≤S_L(Y).**
此式 valid for actual nonreversible active state，不假设高条件 Gibbs，不假定电影只测 L。对 W(L,Y)∈[0,1]，E W=h>0（例如 w(Y)²），记 M=E|X_obs|²，则
    **E[W D(ρ_H|L,Y || ρ_H|L)]≤h B_h,
    B_h=log(1/h)+(d/2)log(e(M+d)/(d h)).**            (1)

证明：联合倾斜 P^W_{L,Y}= W P_{L,Y}/h，相对熵 D(P^W||P)≤log(1/h)。条件 chain rule 得平均 conditional KL ≤该值。又
    E_{P^W}[−log p_L(Y)]
      = entropy_{P^W}(Y|L)+E_{P^W_L} D(p^W(Y|L)||p(Y|L)).
条件 entropy 不超过 P^W 下 Y 的边际微分 entropy；由 E_{P^W}|Y|²≤(M+d)/h，最大熵高斯上端即得 (1)（减去 c 常数）。对于熵可能 −∞ 的情形可先平滑/截断 W，条件密度正且高斯噪声，cross-entropy 非负归一化量，用截断和单调/下半连续完成不等式。全程未引入任何 hidden dimension entropy。

## 2. 与真实被动参考 conditional LSI 的组合

令 μ_H|L 是同 Hamiltonian 的安全高被动数学参考，C_K 为上页裁剪中心 high pair，g_K(L)=E_{μ_H|L} C_K。其 passive conditional concentration 给对任意概率 η_H
    |E_η C_K−g_K(L)|² ≤ C K^6/V D(η_H || μ_H|L).
将 η 取真实读片后高条件 ρ_H|L,Y，真实相对密度 chain decomposition（逐 L,Y）：
    D(ρ_H|L,Y||μ_H|L)
       = D(ρ_H|L,Y||ρ_H|L)
          + E_{ρ_H|L,Y} log(ρ_H|L/μ_H|L).
因此
    **E W |E[C_K|L,Y]−g_K(L)|²
      ≤ (C K^6/V) [h B_h + E W log(ρ_H|L/μ_H|L)].**      (2)
右末项期望在真实 joint(L,H,Y) 下；允许是有号量，若要松化取正部。W 只依赖 L,Y，故可写成真实状态权 E[W|L,H]。这一项是**原 active conditional base**，不是读片附加 entropy。无条件平均 W=1 时，它回到真实 conditional KL；d20da71 已用 passive LSI 和 actual active Fisher 得 O(g_phys² V)。有限稀有质量下不能直接把此上界乘 h；需要真正 weighted conditional Fisher/likelihood 定价。

在 M 至多有限幂、h 有有限幂下端时，读片附加项本身是 O(K^6 h log ξ / V)，所以 30 维原 camera conditioning 不会把 high thermal residual 放大为体积级尾。这给强实际桥/原 posterior 的一个独立控制量。未支付的是活性 baseline 稀有权、clip 大场、全 dressed inverse 以及实际物理 Jp directional covariance。不能将 conditional reference center 代替真实 active center，不能把 (2) 说成实际 residual 已小或 Gate D PASS。无新物理积分及确认集。
