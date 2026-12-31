# R96：实际 high-qA 流修正的静态 Cauchy 上界接口与真实条件协方差方程
2026-12-31。R95 之后不再改变 witness、物理参数或试探函数。只重读现有 R3/4/5/8 无序场，用独立根交叉拟合纯 q gauge，针对 R92–94 缺失的条件波动界。0 新积分、0 实际时间序、0 确认集。两个物理路径不混合，Gate D NOT PASSED。

## 1. 不需要估计密度 score 或真实 conditional density 的人口上界
R91 u=−3q W_1/2，W_j=Σ_H |Y_k|²/λ_k(q)^j，R93 紧支撑 h_R（R95 冻结具体 ψ），d=s³H_R。真实 q 边缘零流使**任何纯 q gauge** g_1(q),g_2(q) 插入下面的表达式不改变 J：
```
f_perp(q,Y)=−3/2[(h+(q/s)h') (W_1−g_1(q))
                 −h q² (W_2−g_2(q))/3],
J=E[j_q f_perp]/d.
```
从 R92 的 actual zero-current 上界 U0=V E b_q²−1.5 C0+.5√B0 ≥V E j_q²，直接得严格总体
```
|J| ≤ sqrt(U0/V)·sqrt(E f_perp²)/d.                 (1)
```
同时 E Var(W_j|q)≤E[(W_j−g_j(q))²]，所以不必构造高维条件概率密度即可用实际静态矩得到**上界表达式**。g 任意，故可在独立训练根学得以降低测试根方差；固定 g 不需要正确拟合。不能把有限档案点值当人口严格上界。

## 2. 真条件协方差的实际生成元充分条件（纯解析）
对高实 Fourier 坐标 Y_i，e_i=Y_i²，m_i(q)=E[e_i|q]，a_i=e_i−m_i(q)，C=E[a aᵀ]。真实漂移 b_i=−(λ0_i+q²/6) Y_i+R_i，λ0_i=9κ_i²+m0/R²≥λ*>0。假设相关有限 R 条件导数可积。定义实际条件中心化反馈
```
r_i=2[Y_i R_i−E(Y_i R_i|q)]−[b_q−E(b_q|q)] m_i'(q),
G=4 diag(E e_i)+E[m'(q)m'(q)ᵀ].
```
用 0=E L(a_i a_j)，且 E[a|q]=0 抹去纯 q 项，得到精确 Lyapunov 方程
```
2Λ0 C+2 CΛ0 = E[a rᵀ+r aᵀ]+2D G−(2/3) E[q² a aᵀ].
```
最后一项负半定；反演正 Lyapunov 算子 ∫_0∞ e^(−2Λ0 t)(·)e^(−2Λ0 t)dt，令 Qr=E[rrᵀ]，用矩阵 Cauchy 和 Young：
```
||C||op ≤ ||Qr||op/(4λ*²)+D||G||op/λ*.
```
故若对真实高块证明 ||Qr||op=O(V^-2)、||G||op=O(V^-1)，则固定有界权的 W=Σw_i e_i 的 conditional variance ≤||w||²||C||=O(V^-1)。这是足以支付 R92/R91 当前自平均债务的一条**实际生成元协方差方程**，无需 clamped T2 或近 Gaussian。还可对 w_t=e^(−2Λ0 t)w 逐方向直接检查 a·r 的有号协方差，而非要求整个矩阵范数。它定位了必须控制的 nonlinear residual 和低坐标导数：m_i'=E[a_i ∂_q log p(Y|q)|q]；R92 的平均 directional Fisher 界不能自动支付条件方差与该 score 的乘积，不能擅设 O(V^-1)。本轮未证明两个矩阵阶在实际 M1 成立。

## 3. 现有有限档案直接复算 (1)
预固定 g_j(q) 为已知冻结 Gaussian 参考能量均值+另一独立根对剩余量的 q/s_ref 二次最小二乘；训练只读对方四链 raw，测试根不能修改 g。R95 的 compact h 仍用既有对应 raw/CV q 标准化与加权 Gram（因此 h 本身是描述性估计，不算独立置信区间）。主 sphere κ>.5，另列 R93/94 的 cube .35 高补块。全部 8 份静态归档哈希复核。W_j² 与 f_perp² 的同根 Gaussian 控制包含确定 q 下完整 Wick covariance（同一权下 2Σ v_k² w_k²），不是把四阶矩简单乘积。无实际时间顺序。

细步 CV pooled（R3–8）：
| R | sphere J 上界表达式 | cube J 上界表达式 | sphere R^1.5 RMS(W1−g1) | cube R^1.5 RMS(W1−g1) |
|---|---:|---:|---:|---:|
|3|.08157|.05826|.09798|.07033|
|4|.07491|.08438|.13271|.15059|
|5|.05300|.12169|.11443|.26537|
|8|.03925|.07467|.15161|.29272|

R8 sphere coarse CV .04043；fine-CV 两根 .03915,.03960，raw fine .03620；sphere CV heldout W1/W2 RMS×R^1.5=.15161,.05043，cube .29272,.16601。两块定义的差异清楚：sphere 比 cube 高最小波数更大，cube 较多强低频腿，不能拿 sphere 的小残余认定 R93 的 cube 实际条件自平均。
R8 sphere R95 的中心 J 实测约 −.00104；上界表达式 .03925 仍足以覆盖 qA 总闭合差额 .01210，甚至 R91 的 .02617，故**远不能据此宣称零模流可忽略**。R8 cube 上界更松；固定有限尺度上 (1) 有比直接 J 点值更稳健的物理接口，但总体上界需真实稳态及独立统计误差认证。该数据同时支持需要继续验证 actual high-energy residual，未证明 R^-3/2 一致尺度。保留 raw/coarse/fine 两根，以及所有结果，不通过经验下降率外推临界指数。

## 4. 剩余范围
R92 给出 actual j_q RMS 的一致小幅度上界，R93/R94 给出真实 clamped/低背景熵二分，R95 高阶 closure 未通过，R96 进一步把高 qA 流的证明问题变成可计算的静态上界表达式和真实条件协方差 Lyapunov。既有有限尺度档案仍不足以认证 ||Qr||op 与 ||G||op 的渐近阶；不能用 Gaussian cavity、固定 ξ/L 或点值很小宣称 Gate D 通过。下一步只做实际定量界或可证明的反例；若无法证明，明确最小新证据需求而非继续堆相似指标。
