# 真实 stationary 典型观测域中的短间隔投影系数：旧无序根的严格形式/有限样本诊断
此轮响应用户要求 typical field，不借由极端远尾支持声称真实原 .004 下界。真实五帧原 detector mean Ȳ=O+N_Γ/5 at h→0。固定标准化每个实分量 |Ȳ_j|≤3 为 D（未按任何实际有号点选择阈值），源方向与先前 PROJECTED_CURRENT_SOURCE_DIRECTIONS.json 相同；A/B-even scale=1, B-odd sqrt(5/R)，所有六旧无序根、原参数、粗细步均使用。无新 acquisitions、未读取时间顺序、未访问确认。

## Exact population localized coefficient lower
真实 coalescent KL coefficient I/h²=20E|m(Ȳ)|²，m=Γ^-1/2 E[Cv|Ȳ]。取原 frozen vector field f(Ȳ) 乘 1_D，便有
 **20 E[1_D |m|²]≥20 (2 w·ℓ_D−wᵀ G_D w)**,
其中 ℓ_D=E[m·1_D f_basis]，G_D=E[1_D f_basis f_basisᵀ]。这是 Cauchy/平方 nonnegative 下端，negative estimate 仅表示该 trial 不给 positive certificate。对 phase/radial 原 polynomial tests，将 detector Gaussian convolution `E[1_D W(Ȳ)|O]` 精确写作各分量截断 raw Gaussian moments 的乘积。方差 v=Γ_j/5, |Y|≤L=3：
 m0=Φ((L−x)/√v)−Φ((−L−x)/√v),
 m_n=x m_(n−1)+(n−1)v m_(n−2)+v[(-L)^(n−1)φ_v(-L−x)−L^(n−1)φ_v(L−x)],
 ∂_x m_n=(m_(n+1)−x m_n)/v.
实际 score-free weighted stationarity pairing 用 expected drift plus D_C∇ of convolved gate/test；包含 gate 的 derivative，不能先忽略 boundary 后乘 gate。Gaussian polynomial Gram 同样 exact analytic convolution；数值用 SciPy normal CDF/density，非区间 certified evaluation。所有 control variate 系数只从另一独立 fine root 拟合 centered variance，不拟合有号方向，held coarse/fine 各自原样评估。源权重不按数据调节。

## 真实旧静态根的 nominal typical-domain diagnostic
Fine level：
|R|root|D mean mass|B odd lower diagnostic (SE)|A diagnostic (SE)|
|---|---|---:|---:|---:|
|3|1131|.99999465|245.056 (11.414)|.0455 (.1199)|
|3|1132|.99972222|194.328 (23.478)|−.0279 (.1028)|
|4|1141|.99987051|217.872 (60.810)|−.1532 (.2472)|
|4|1142|.99984996|251.812 (64.675)|−.3189 (.1364)|
|5|1151|.99986111|165.596 (40.562)|−.00320 (.1271)|
|5|1152|.99937922|153.054 (32.431)|−.5096 (.2127)|

B odd source方向仍 6/6 nominal 正，远离单纯远尾的 infinitesimal support（该 gate 的名义 probability ≥99.9379%）。A 仍未可靠排零，不能以负 trial 报负 current。全部 roots/levels/B even sector 原样保留。真实 finite-step、finite burn、finite dependent chains 的误差不能据这些 SE 自动转成严格 population interval。本阶段**仅 exact localized short-gap coefficient functional + old static nominal values**，actual h=.004 finite-gap signed contrast/remainder 与 whole KL upper 仍需付款。实际 full latent radial path rare leakage 已由独立 rigorous ledger 控制，但这不会替代上述 forward propagation fee。

复算 static_typical_gated_current.py 和 STATIC_TYPICAL_GATED_CURRENT.json。无采集、Gate D NOT PASS。
