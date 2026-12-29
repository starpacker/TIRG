# 原 Gaussian 相机的 observed mark 小量：相对密度 L² 导数保持 p^(1−ε)，不需均匀密度下界

这是 main Gate D 的一个数学连接，补充已有 tirg_actual_rankfree_marked_log_smoothing 的 TV 导数估计。TV O(p_B J_B) 本身不等于 H=O(p_B²J_B²)。以下使用原白化 Gaussian detector 构造真正的相对 L² 导数界，适用于**有共同真实正基准密度且 observed mark 已确证小**的 visible-polynomial source。原潜在电影分布任意，不替换模型。

## 1. 设定和无潜场尾假设的 shift bound

令实际 latent visible movie X∼ν（任意 finite dimension，原噪声已白化），Y=X+N, N 独立标准 Gaussian，m=ν*φ。signed latent measure μ=gν, |g|≤1（或固定常数），M=μ*φ, w=M/m=E[g(X)|Y]。定义 p=||w||_{2,m}。g 可以是对额外 actual latent random variables 的条件期望；关键是独立 detector noise、|g|≤1、同一个真实基准 m。p=0 则 M=0，所有导数为0。

对 translation a，T_a M(y)=M(y+a)。actual Gaussian shift 的 Rényi bound 完全不依赖 ν：
    ∫ m(z)^{q+1}/m(z−a)^q dz ≤ exp[q(q+1)|a|²/2], q>1.
证明在同一个 X 的联合 Gaussian shift distribution 上用 convexity/data processing，直接积分 conditional Gaussian likelihood ratio。由变量代换和 Hölder，利用 |w|≤1：
    ||T_a M/m||_{2,m}²
       = E_m[w(Y)² m(Y)/m(Y−a)]
       ≤ p^{2(1−1/q)} exp[(q+1)|a|²/2].
即 ||T_a M/m||₂≤p^{1−1/q} exp[(q+1)|a|²/4]。没有对 m(y) 作逐点正下界，也不把 hidden mark norm 当 p。

更高导数的统一大数值兜底：任意固定多重指标 β，
    (∂^β T_a M)(Y)/m(Y)
      = E[g(X)(−1)^|β| He_β(N+a) exp(−a·N−|a|²/2)|Y].
Jensen 对所有 fixed L^r(m), r<∞ 给 finite C_{β,r,A} for |a|≤A，独立于实际 X law。这是 pure Gaussian noise identity，不需实际 latent 高矩。

## 2. 有限差分得到相对 L² 的小导数

给固定非零多重指标 α，k=|α|。任意 ε>0，取 q 大使 1/q<ε/2，再取 η>0 使 kη<ε/2，步长 s=p^η。用 fixed 足够高阶的有理 Vandermonde difference stencil：

一维 derivative order k_i 的节点 j=0,…,L，权重 a_j 满足 Σ a_j j^n = n!·1_{n=k_i} 对 n≤L，取 L≥k_i。多个坐标用 tensor product 形成
    D_s^α M(y)=s^-k Σ_{j∈{0,…,L}^d} c_j M(y+s j).
Taylor 整体阶 L 的多元展开精确留下 ∂^α，余项为有限 integral of order L+1 derivative at bounded shifts，故
    ||(D_s^α M−∂^α M)/m||₂≤C_{L,α} s^(L+1−k).
所有导数在上节直接 Gaussian identity 中定价，不把 Fourier 核当作 weighted L² contraction。有限和 translation 价格给
    ||D_s^α M/m||₂≤C_{q,L,α} s^-k p^(1−1/q).
选固定 L 使 η(L+1−k)≥1，则
    **对每个固定 α,ε>0,  ||(∂^α M)/m||_{2,m} ≤ C_{α,ε,d} p^(1−ε).**
常数可很大但固定，不随实际 latent ν 或临界尺度变化。若 p 有 independent finite-power lower in ξ，得到 p ξ^{o(1)}（逐 ε 选固定 stencil），不使用 log tail 近似等于实际。这个结论弱于真正 logarithmic factor，但足够 subpower 目标，并且是相对 L² 而非 TV。

## 3. visible polynomial covariance 的可用 version

对固定 visible latent polynomial P(X)，原 Gaussian identity (y_i+∂_i)M = ∫x_i φ(y−x) μ(dx) 且这些 operator 两两交换，故 P(y+∂) M/m=E[gP(X)|Y]。右边展开有限个 y polynomial×derivative ratio。由 §1 导数的任意 fixed L^r uniform 兜底，插值 §2 small L² 到略高于2的 L^r；然后 Hölder 乘 y polynomial。若真实原白化 Y 对应各固定阶 moment 为 ξ^{o(1)}，遂
    || E[gP(X)|Y] ||₂ ≤ p ξ^{o(1)}×固定系数大小。
同理 w E[P(X)|Y] 的相对 L²（用 |w|≤1, Hölder and normalized P moments）保 p。因而实际 visible-polynomial signed conditional covariance
    E[gP(X)|Y]−E[g|Y]E[P(X)|Y]
在同一 m 下给 O(p ξ^{o(1)})。如果从实际 time-odd marked coefficients 确证另一个 J_B 的归一化因子，便给**该 polynomial part 的 actual relative L² ≤p_B J_B ξ^{o(1)}**，从而其 squared fee ≤p_B²J_B² ξ^{o(1)}。必须使用同一个完整原输出的正基准 m，不能仅 central cut marginal small p 就声称整个 joint window mark 也 small。

扩展：若另有实际 output V 作为 auxiliary，joint baseline law( X,V) 以及同一 signed gν，Gaussian noise 与 (X,V,g) independent，则上述 translation 在 Y 坐标、V 保持不变地成立（conditional Gaussian Jensen 和 Rényi 对 joint measure 仍适用）。p 仍然必须是 **(Y,V) 上** verified actual posterior mark norm；添加未观测 latent V 可能增大 p，绝不能借此把隐藏信息当 camera 信息。

## 4. 适用边界

本证明解决「在真同一基准 m 的可见有界 mark 及有限阶 derivatives」的 relative L²，而不是将已有任意 TV kernel bound 自动平方。在实际 C_o+D_o 的 signed tensor window pieces，必须先证所用 joint baseline domination 和 observed mark norm 等同原电影 p_B（以及 actual normalized polynomial Gram/coeff J_B）。若仅有 measure-valued TV 和不同 m，不足以使用本 theorem；hidden nonpolynomial residual 仍需真实 high conditional control。本恒等式不要求新数据、不改变 detector、不从 scalar derivative bounds 推 critical exponent。Gate D 未通过。
