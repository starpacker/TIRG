# R5 真实完整静态弱系数：pair5 首次严格双根排零

独立共轭场/质量校准路径，实际 binary 偶被动 Gibbs；不改变原零场离散 MH，不新增物理数据，不打开确认集。这里的 K_B 是一阶弱主动静态系数，**不等于有限驱动 KL、完整时间电影或额外临界指数，也不等于 Gate D。**

## 1. 匹配 Gaussian solenoidal trial
对于高 Fourier 三元组 p,q,l，λ_p=Kp+m，定义 c_p=(Kq+Kl−Kp)/2，Gaussian potential gradient coefficient
g (λp c_p+λq c_q+λl c_l)/(λp+λq+λl)。
对真实高 source 选择 V=β−∇φ_G−bbar e0；高向量系数恰为 β 减上述 gradient。严格有理验证
`c_p−(λp c_p+λq c_q+λl c_l)/sumλ = [λq(Kq−Kp)+λl(Kl−Kp)]/sumλ`，
与 source Hodge 2-form coefficient 完全一致。旧 C(χ̂) 不直接拼入新 Y。

在同一 Gaussian solenoidal a、exact binary camera-scale 的 ideal OU primal W，构造 full48 Fourier weak C；符号主项以同一 Poisson control 做 directed exact-rational/guarded overlap。真实 binary density hat 比较；actual r/u 与 Poisson decimal generator 差通过显式 x∂φ/normal-order cubic ∂φ 范数支付；active g 的理论 sqrt 与 binary 差、native camera rate gradient bridge 均额外收费。C_new 区间依次 [-.227317906,-.075858651]、[-.235215728,-.101545727]、[.255695512,.390069835]。

## 2. 真 Hodge 交叉残差的完整 signed cap
统一 δ=−div_μ，a=δ V,b=δ(−W)。真实 Hodge 2-form 的 δμ-divergence-free 部分可直接去除；Y 与 F_b=−Z 为实际二阶 representation 的剩余 flux。Gibbs gradient projection P：
`⟨a,A^-1 b⟩=⟨P Y,P F_b⟩`。
严格绝对和 signed bound 来自 0≤P≤I：
`0.5⟨Y,F_b⟩±0.5||Y||||F_b||`。
高向量全514模式覆盖、全部 charge masses 同 key 合并后平方；两个 frozen low controls Q r_b 范数由条件 Jensen contraction 和严格 Gaussian moment/density 比较。两根 full Y norm ≤.268213755/.268239739。b norm ≤.527531441/.510941553/.433100423。实际 μ cross intervals 已严格，low Q 不进入 cross；native-to-ideal rate bridge 向外保留。

## 3. 完整 K_B=C_new+逆残差 静态总体区间
|冻结根|pair2|pair4|pair5|
|---|---|---|---|
|0|[-.338660657,.040043828]|[-.342365657,.008302784]|[.163541168,.477529396]|
|1|[-.338613684,.039954245]|[-.342308909,.008237121]|[.163599730,.477491268]|

**pair5 在两根真实完整静态弱系数都严格为正（2/2），不是仅主项排零。** pair2/4 仍跨零，严禁把局部结果冒充3/3或全部 Gate D。此前 nominal 全6/6 记录保留，不取代严格验收。下一步求更窄交叉矩或实际 Gaussian Poisson residual 的有号重叠及独立 x-dependent trial，就原 pair2/4 不放宽门槛。跨尺度 θ 尚未证明。

程序 passive_R5_C_hodge_final_assemble.py 将所有依赖证书的外向数值重新组合；保留 inspectable exact low/high、signed Gram、ideal-vs-native bridge 和成本。不依赖实际方向样本或统计置信区间。
