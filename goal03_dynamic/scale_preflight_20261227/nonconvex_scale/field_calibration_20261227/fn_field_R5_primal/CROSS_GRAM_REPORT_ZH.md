# R5 Hodge physical vector signed cross Gram: exact Gaussian mean + strict Gibbs interval

保持原同一 frozen R5 passive potential，实际 binary r,u,m,g；a 系数来自已冻结 R5_PASSIVE_CONDITIONAL_BBAR_CONTROL energy/reg=.0001 两根。无新数据和物理采集。此为对实际逆算子矩阵的**向量 Gram Loewner 上界素材**，不是 inverse offdiag 本身，不能由其宣布弱 KL/Gate D PASS。

## 正确符号与支持

统一 δ=−div_μ 及 physical Fourier vector F，Σ F_k conj G_k 为 Euclidean physical dot。b 的 Hodge covector Z 来自上一报告，F_b,k=−Z_-k；b 的 exact full-vector support 仅 42 camera high modes (K=9,18,45), **Z0=0 identically**。因此不论 a 的 low component 为 conditional centered Q r_b 或 r_b，cross 中严格为0（无需额外近似）。a 的实际 physical high flux 由 collaborator compact exact export：
```
Yp^H=Σ_{q+l=p,p,q,l≠0} [2g(Kq−Kp)/(Kp+Kq+Kl+3m)] (Pq+(Kq+m)Xq)Xl,
Yp^mix=−P0·2(c_K+d_K x²)Xp−4d_K x Xp.
```
actual P 是 true passive drift。使用相同 binary mass 6547816333015511/2251799813685248, r=-4462154872427011/2251799813685248,u=7505999378950827/4503599627370496,g=8930491573653433/576460752303423488。c,d 从原 frozen reader exact binary expansion 导出。b tiny rate bridge 保留并单价支付。

## Exact Gaussian signed cross coefficient

对每个 b covector Z_k 的 canonical Wick word w（d2,4,6），匹配 a physical component k 的反号 word −w。Gaussian inner product 为 −Σ_k Eν Y_k Z_k。高 a degree4 coefficient 从所有 distinct l in −w 直接计算 cube 3-monomial multinomial multiplicity，q=p−l；degree2 有线性 mean-field ℓ A 与 cube contraction −u/2 pairmultiplicity Σ_l A(p,p−l,l)s_l。独立 small R2 rational fixture 对 raw polynomial Gaussian Wick normal ordering 1215/1215 checks；mixed high raw exact normal-order，正负系数完整累积，前述 guarded long double 误差 1e−8 abs mass。6组 signed Gaussian mean：

|pair|root0|root1|
|---|---:|---:|
|2|+.00455972806|+.00451711722|
|4|+.00269858097|+.00268966646|
|5|−.00469478365|−.00467434939|

Gaussian 存在符号，但不能直接证明真实 μ cross 符号。

## 真 Gibbs cross 误差

为避免 whole a norm 放大误差，仅计算 a restricted 42 high components，三 cubic shell 代表 p=(1,0,0),(1,1,0),(2,1,0)，用全部48 signed permutations 及 stabilizer multiplicity 恢复完整 norm/charge block（不是三个设备数据）。degree2/4/6 signed 高+mixed coefficient map 先合并后 norm，17,476,666 guarded deterministic contribution calls。a restricted Gaussian L2≤.115081422/.114886153，L4≤.159175488/.158842240，Gibbs L2≤.167530115/.167212611；b vector norm 见 HODGE_FOURTH_BOUND.json。计算 mixed Wick variance: Q=<Y,F_b>，Q²可用两独立 auxiliary η、ξ，固定 output matching AB/CD；source Wick four vertices A,B,A,B。所有 source graph cuts 取最小 Cauchy contraction bound，同原 charge block proof，**no edges crossing AB/CD** 项精确就是 (EνQ)²，移除后求 Var upper。另与 Cauchy fourth upper 取较小；597 labelled source graphs，rational scalar H2·H4 toy exact variance2544 复核。真密度转移
```
|Eμ Q−Eν Q| ≤ CV(D)·sqrt(Varν Q), CV≤.673630945581.
```
逐项支付 b actual binary rate bridge true Gibbs norm差≤2.703e−16 × restricted a norm。严格结果见 HODGE_CROSS_BOUND.json：

|pair|root0 true Gibbs cross interval|root1|
|---|---|---|
|2|[−.081194313, .090313769]|[−.081086662, .090120896]|
|4|[−.077258308, .082655470]|[−.077131535, .082510868]|
|5|[−.068145199, .058755632]|[−.068016821, .058668122]|

可与 actual restricted a vector L2 upper × full b vector L2 upper 的 Cauchy 区间相交，或与另外 variational inverse lower matrix 闭合；上述区间尚过零，不证明任何 cross sign。使用本向量 Gram 上界时需与 a full diagonal（包括无法被 b 支持覆盖的其他 high/low components）一致，不能用 restricted a diagonal 替代 full diagonal。

## 负结果：high-only Gaussian Poisson b

pair2 high-only Gaussian inverse u=A_G^-1 b_high，精确 Gaussian zero-positive vs high-only variance .85252075/1.31322487；实际 generator difference 按 mean-field、全 Wick 2/3 contraction、r1 pretrace 逐项签名合并（310,441,890 deterministic calls）。在 B_POISSON_GEN0.json，r0 泛 charge block 粗上界仍导致 Gaussian residual L2≈1.421 的诊断，p8 hypercontractive true transfer diagnostic≈5.56，比原 b L2 interpolation ≈4.26 更松；没有取得更强 strict residual 证书，保留源/负结果，不进一步花大量计算重复 roots/pairs。此 diagnostic r0 operator 为数值前置 estimate，不混作严格证明。本次更有价值的是 exact Hodge H−1≤.527532/.510942/.433101。

