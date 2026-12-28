# 固定物理驱动的实际 UV→低模正确子：独立高壳热算符与不可逆源
2026-12-28。保持原 3D interacting physical family 的工程 Fourier 球与 g_R²=3/(2500 R), actual radial moment bounds E Z^m≤C_m R^m（已证范围 |r_R|/R²≤.17,|H_R|/R^(5/2)≤.15）。没有将 Gaussian anchor 当真实稳态，没有新增物理积分。目标是把已知 high-high forcing 与物理热算符及真实 odd-chain 源联系，不声称临界 p/J 或 Gate D。

## 1. 实际逐点正确子就是高壳热算符 + 小余项
固定低非零 charge k（A/B camera 可见），高壳集合 U_R={p retained, |p|≥ηR}，η∈(0,1) 固定。实际低模主动 high-high 二次项
    β^HH_k=g_R Σ_{p+q=k,p,q∈U_R} c(p,q) X_pX_q,
    c(p,q)=−9 p·q=(K_p+K_q−K_k)/2.
引入仅作为数学主算符的 real diagonal OU a_p=K_p+m,m>0固定；定义高壳正确子
    h^HH_k=g_R Σ c(p,q)/(a_p+a_q) X_pX_q,
以及独立物理高壳局部质量/热 Fourier 算符
    E^HH_k=½ Σ X_pX_q.
对原真实 field，逐点 algebra exact:
    h^HH_k = g_R E^HH_k − g_R (K_k+2m)/2 Σ X_pX_q/(a_p+a_q).
所有 high p,q 有 denominator≥18η² R²。由 Σ|X_pX_q|≤Z=Σ|X_p|²，得
    |h^HH_k−g_R E^HH_k| ≤ |g_R|(K_k+2m)/(36η² R²) Z.
因此在已经保护的实际 radial moments 下，真实 L²(ρ_R) 的余项 O(R^−3/2)，**无需 Gaussian Wick 独立、弱驱动或猜测 R3 p 的临界行为**。这不证明 h^HH 本身小：恰说明其能量型低 charge 重叠必须由独立 thermal operator matching 处理，不能把整个 high-high forcing 自动消成白噪音。k=0 时另行中心化、同一误差上端乘2即可。

## 2. 真实 martingale 的能量和 charge 结构
由实际 Itô（整个 interacting Galerkin，非 OU path）使用上面的固定 polynomial h，得到
    ∫ β^HH_k dt = h_k(X0)−h_k(Xt)+M_k + ∫[(b−b_G)·∇h_k]dt,
M_k=√2 ∫∇h_k·dW。b_G 仅为 diagonal reference，未代替 b。逐点 |c/(a_p+a_q)|≤1/2，真实任意实方向 w 有
    |∂_w h_k|≤|g_R|√Z ||P_H w||.
每个 normalized real combination 的 bracket density ≤2g_R²Z，stationary E bracket/dt ≤(6/2500) C_1 =O(1)。由于 h 只依赖高壳场，和任意固定真正低 Fourier Brownian 的 cross quadratic variation **逐路径严格零**。这不是 Gaussian martingale CLT 或 claim bracket 已集中。
同样 remainder gradient operator norm ≤ |g_R|(K_k+2m)/(18η²R²)√Z。故 h 与 g_R E^HH 的 martingale 差在任意固定工程时窗的期望 square sup O(R^-4)，由 true Doob 和 radial C1，无 Gaussian 假设。

更清楚地，用 original complex Fourier 双线性 ∇X_p·∇X_q=δ_{p,-q}：
    ∇E^HH_k·∇E^HH_l
     = Σ_{p∈U_R,k−p∈U_R,l+p∈U_R} X_{k−p} X_{l+p}.
k+l 的低 charge 热算符（投影边界交集必须保留）。l=−k 就是实际 high-high power Σ|X_{k−p}|²；l=k 对应真实低 charge 2k 的热算符。真实 stationary translation 给 k+l≠0 时该**平均**严格零，但路径 bracket fluctuations 并非零。因子 g_R² 把这些实际热型二次量放进同一 bracket 结构。要得到 Gaussian anchor 那种真正 time-symmetric 常强度，还需这些低 charge thermal composites 的实际时间集中、active/reservoir feedback 与 nonlinear residual 支付；global E Z²=O(R²) 只能给 O(1) bracket fluctuation 上端，不能推出消失。

## 3. 与 K_* 的物理关联
原 actual parity raw telescope 中 d×B 的 high-high→low 方向不能仅靠 camera charge rule 消去。本页给真实高壳 corrector 对 independently defined physical thermal composite 的 O(R^-3/2) 误差，和真实噪声正交、O(1) bracket upper。可将其作为 actual RG matching 接口：区分 e_HH 的 slow energy/spin overlap 与 orthogonal fast reservoir；若独立热算符谱、bracket concentration、真实 self-action terms 和 signed propagated v source 都付完，才可把 leading UV effects吸收进时间对称噪声/参数并讨论 remaining Jp。上页 calibrated old static data 的 HH/total power R3→R5 nominal 增大，恰说明不能盲丢 high-high 部分；它不证明实际总体或本页极限。
未证 slow overlap 的 ξ 幂、正统 3D fixed point 或 K_*²/(1+B_*)=ξ^{o(1)}。此为真实数学分解，不替代既有 Gaussian anchor 的极限计算或原固定帧距 D3 总流、完整 KL验收。Gate D 保持未过。
