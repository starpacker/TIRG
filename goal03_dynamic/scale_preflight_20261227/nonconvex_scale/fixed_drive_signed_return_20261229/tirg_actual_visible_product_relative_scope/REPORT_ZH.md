# 可见多项式的 pJ relative L²：product baseline 可付，但原 joint baseline 不可偷换

结合此前 tirg_actual_full_movie_visible_polynomial_covariance（marked kernels m_a,n_b）和新的 actual Gaussian derivative theorem 560ea0b（相对 L² observed mark 保小）。这里明确一个能付的 joint measure 范数及它为什么仍不能代替原 p+q。此是 D-B03 的工具，不宣称整个 noisy-cut hidden covariance 已闭合。

## 1. 每一侧的真实正基准

令 Z 为原真实 cut Gaussian readout，Y_a、Y_b 为放映方向下的 pre/post noncut window。对 time-even mark m_a，若已核对它的 latent signed joint law 被真实 four-arm (Z,Y_a) joint marginal M_a^+ 支配（等价 density 为 E[σ|Z,Y_a]），那么它的 observed relative L² norm≤p_B 由同一原电影 posterior Jensen，**强于**仅对 Z marginal 的 TV bound。这里 time-even 的 forward/reverse 混合及 shared cut noise 必须与实际 joint distribution 匹配；不能拿等权人工 product baseline 替代 M_a^+。

固定可见多项式 ψ(X_vis)，对 a 侧 true kernel covariance density
    D_a(z,y_a)=m_Z(z) Cov_z(m_a,ψ)
     =ψ(z+∂_z) M_a^signed(z,y_a)
        − M_a^signed(z,y_a) E[ψ|Z=z].
新 Gaussian derivative lemma 对 z shift、附加真实 Y_a 不变，由 noise 独立给
    ||D_a/M_a^+||_{L²(M_a^+)} ≤p_B R^o
在真实 fixed-degree normalized moment 条件下。对乘子 E[ψ|Z] 使用原 conditional Jensen 和同一 relative mark；没有要求 m_Z pointwise lower。

b 侧 time-odd mark n_b 同理若真实 (Z,Y_b) 正基准 M_b^+ 下 observed relative norm≤J_B，以 latent polynomial Hermite/derivative 得 signed joint weighted moment
    ||m_Z E[ψ n_b|Z]/M_b^+||₂ ≤J_B R^o.
再 marginalize Z（条件 Jensen contraction）和真实 Gram inverse，得到 polynomial coefficients c_j(y_b) 的 relative L² against actual post marginal m_b^+(y_b) ≤J_B R^o。实际不可见 sign mark 或 different playback base 不允许替换上述前提。

因此对应的 signed product source
    D_poly(z,y_a,y_b)=Σ_j D_{a,j}(z,y_a)c_j(y_b)
满足 **||D_poly/r||_{L²(r)}≤p_B J_B R^o**，r=M_a^+(z,y_a) m_b^+(y_b) 为明确的 product baseline。有限和 use triangle，multiplicative L² factor 来自这个定义的 product，不是假设 actual pre/post independence。实际 coefficient Gram 仍需独立归一。

## 2. 为什么这不是原电影 H 的直接证书

真实 joint m(z,y_a,y_b) 不等于 r（pre/post 在真实 sign、hidden cut 混合后仍相关）。relative L² 是基准依赖的：从 r 转换到 m 需要 
    ∫ |D_poly|²/m = E_r[|D_poly/r|² · r/m]
的实际有权 inverse density 价，或先与其余 covariance/mismatch source 联合抵消。不能把 product reference 当 actual joint H denominator。

一个 elementary correlated-Gaussian 辅助反例：两窗口 Y_a=X+N_a,Y_b=X+N_b，共用一个 latent X~N(0,L²)，各自原独立单位噪声。真实 joint m 在 difference direction (Y_a−Y_b)/√2 上 variance=1；product r variance=1+L²。对任意固定 α>0，沿该方向
    ∫ r^(1+α)/m^α
的 Gaussian exponent positive growth if (1+α)/(1+L²)−α≤0，即 L²≥1/α；于是 ratio moment 发散。两 real window marginals 都正确，问题只在 dependence。这是 synthetic density algebra，不是原 M1 trajectory 反例；它说明没有 universal product-to-actual L² transfer。仅有 finite-power latent moment 或 marginal Gaussian smoothing 并不能保证任意高 inverse moments。

## 3. 对 D-B03 的明确下一步

必须保留实际 full noisy movie joint baseline，并尽可能把 signed window terms 先合并。一个可能线路是 conditional polynomial projection 的系数也依赖实际 pre+cut，使相对基准为 m_b(.|pre,Z) 而不是 unconditional marginal；但 conditional Gram、noise inverse、actual posterior p/J 以及中间 hidden covariance 均需再证明。另一线路是用 true conditional bridge 对上述 ratio 在 **signed source 权** 下定价，而非无条件 D_α；Agent3 的 actual orbit/conditional entropy 工具可用于此。

结论：相对 L² derivative 提供了比原 TV 更精确的一侧证书、并定位了最后真实 joint denominator；不能据此平方原 C_o+D_o 的 TV 上界并宣布 H_A bound。没有 physical 数据或 confirmation，Gate D OPEN。
