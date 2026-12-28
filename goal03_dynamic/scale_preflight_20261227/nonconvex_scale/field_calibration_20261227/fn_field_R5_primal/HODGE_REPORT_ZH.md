# R5 实际普通 OU primal b 的 Gaussian Hodge 2-form H^{-1} 证书

仅 true passive Gibbs 模型（同原 frozen binary R5），无新物理数据，无 Gate D/Phase PASS。保留 full cubic camera B orbit 所有48张坐标/sign map（24 distinct triples doubled），先全轨道求和再 norm。目标是 signed weak primal–dual 内积可用的 H−1 norm/PSD vector Gram，不是直接 b 的 L2 RMS。

## 精确结构

物理 Fourier conjugate 约定 X_-k=conj X_k，实 Gaussian cov E X_k X_l=δ_{k,-l}/(K_k+a)。用 covector index k：W_k 乘 drift R_k，metric norm Σ_k|W_k|²，physical Fourier vector component 是 W_-k。定义正散度 δ_μ W=Σ_k(∂_{X_-k}−G_μ,k)W_k。实际 OU b=W·(P+rates X)=δ_μ W，因为 Gaussian OU weighted divergence exact zero（实际 frozen binary 相机 rates）。

先以精确数学 λ_k=K_k+a 构建 W_ideal，归一化 S 保留实际 binary frozen 值。在各 Fourier Wick word :X_w: 上，
U_k=(A_1)^{-1}W_k, A_1=−L_G+λ_k, eigenvalue λ_k+Σ_{t∈w} λ_t。
令 B_kl=∂_{X_k}U_l−∂_{X_l}U_k。用 exact rational 符号代数验证：
* B_kl=−B_lk，Hermitian reality；
* δ_ν B_k=Σ_l(∂_{X_-l}−λ_l X_l)B_kl=−Σ_l λ_l :X_l B_kl:=W_ideal,k；
* 所有 3 pairs 均逐 word rational equality；各336个 B monomials，degree1或3。

δ_μ δ_μ B=0 由 antisym 与加权散度 commute。故真实 b=δ_μ Z，其中
```
Z_k=Σ_l B_kl(X) ΔG_l(X) + (W_actual,k−W_ideal,k),
ΔG_l=(r−a) X_l+(u/6)(Π X³)_l
     =(r−a+u Eνφ²/2) X_l+(u/6):Π X³:_l.
```
实际 binary camera rate 与 ideal λ 的差，使用 exact rational Wdiff proof，三个 vector Gibbs L2 upper 1.912e−16 /1.733e−16 /2.703e−16，已支付，不把浮点近似更替为物理模型。Gibbs H−1 duality 对任何试函数 true high Dirichlet energy 成立：||b||_{H−1}≤||Z||_{L2(μ;H)}。

## 证据与 cross Gram

HODGE_B{0,1,2}_RATIONAL.txt：每行 k,l,degree,word indices, numerator,denominator；lex mode index 0…514。HODGE_WDIFF*_RATIONAL.txt：k,degree,word indices,numerator,denominator，raw monomials。hodge_vector_evaluate.py 对既有 conjugate X 和 actual passive P 返回 covector Z；其 physical Fourier vector 在 +div convention 是 Z[...,::-1]；如果另一个 collaborator 以 δ=−div convention，b flux 改成 −Z[...,::-1]。cross Gram 必须统一这个符号和真实 metric。deterministic native fixture 最大相对误差约5.21e−18。任何数值 QMC cross Gram 都不是严格证书；应使用 signed analytic Gaussian cross 与真实 density transfer 或更严格 quadrature。

Z product 中所有 Fourier cubic triple、Wick cross contractions，full orbit signed coefficient map 先累积后 norm，guard 1e−8×abs coefficient mass + 正和 guard；direct complex fixture ≤6.5e−19。degree2/4/6 masses见 HODGE_Z*.json，Gaussian vector L2 ≤0.230718 /0.226381 /0.197465。原 Hilbert OU HC q=16/7 与 density p8 得 H−1≤.737223/.733364/.637651。

## 辅助 Gaussian η 第四矩界

令独立实 Fourier Gaussian η cov δ_{k,-l}，Y=Σ Z_k η_k，则 Eη Y²=||Z||²，Eη Y⁴=3||Z||⁴（Z 此处先不含 tiny bridge）。对 source degree n tensor T_n normalized by sqrt(n!)，保留 auxiliary degree1。计算选取 r 个 source slots 的 momentum block Frobenius² mass B_p；Σ_p B_p² 上界 self contraction squared。若 cut 同时含 η，利用总 momentum0 取 complement source slots n−r。所有 source cuts 0…n 直接从 full vector coefficient map 得，严格加 guard。

四顶点 source Wick graph 无自环，边重数 e_ij，系数 sqrt(Π n_i!)/Π e_ij!。η 有三个 matching；由于已对全部 ordered source degree tuples 求和，三项相等，所以固定 η matching (12)(34) 后 /3 正好消去因子。每个 graph 取三个 opposite vertex cut 的最小 Cauchy contraction upper，cut12/34 含 η，另外两 cuts 不含 η。所有实数幂由 interval arithmetic。单维 Hilbert vector H2+H4 的独立 direct normal polynomial moment fixture 检查图计数。输出 HODGE_FOURTH_BOUND.json，用最优 p density 转换真正 Gibbs H−1，严格加入 bridge。该证书仅给 PSD upper，不能自动证明 signed <a,A^-1 b> 或完整 weak coefficient，更非 Gate PASS。

二阶 hat 更紧 density p4≤1.532160859907,p6≤1.995267486160,p8≤2.778613830253 已更新到最终 HODGE_FOURTH_BOUND.json；较松第一阶版明确保留 HODGE_FOURTH_BOUND_FIRST.json。
