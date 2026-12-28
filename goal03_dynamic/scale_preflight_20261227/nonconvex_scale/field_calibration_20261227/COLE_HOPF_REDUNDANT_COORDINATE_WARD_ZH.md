# 非微扰 RG 匹配的必要负控制：纯坐标 p 的五帧完整抵消
范围：实际有限 Fourier Galerkin、固定真实驱动 g,H、原五帧 lags 与所有冻结原相机。数学恒等式，未改变实际实验或获取新数据。

将第一个参数 g 定为物理驱动；**另引仅作变量替换的** λ，令 F_λ(x)=P[(exp(λφ_x)−1)/λ]，其 inverse 在 λ=0 的 readout tangent 是 −P(φ²)/2。F_λ 的局部乃至全 image invertibility 见 PROJECTED_COLE_HOPF_RG_MATCH。这里 λ 不改原物理路径 law，完全不同于人工只改观测的 p control family。

令 T_λ f(x)=f(F_λ(x))，D=∂λ T_λ|0=½P(φ²)·∇。对任何原 stationary μ_g、真实任意 lag τ semigroup P_τ、原 detector multiplication M_i，变换后的对象为
 μ_{g,λ}=μ_g T_λ,
 P_{τ,λ}=T_λ^-1 P_τ T_λ,
 M_{i,λ}=T_λ^-1 M_i T_λ.
最后一个等式正是原冻结 detector 在新坐标中正确表示的非线性 readout。设 A=M_0 P_h M_1 P_h M_2 P_h M_3 P_h M_4，或任意实际帧距与特征组合。在任意 λ，μ_{g,λ} A_λ 1=μ_g A 1。特别是
 ∂λ(P_{τ,λ})=[P_τ,D], ∂λ(M_{i,λ})=[M_i,D],
 ∂λ A_λ=[A,D],
 ∂λ μ_{g,λ}A_λ1|0 = μ_g D A1+μ_g[A,D]1 = μ_g A D1 =0.
原 forward、原 reverse 电影以及任意原 A/B noisy characteristic test 分别满足；任何合法物理 g（包含非零 active current）下都成立。因而混合 ∂g∂λ 亦为0，在可微域亦可直接精确核对。没有依赖 Gaussian approx、弱驱动、短时距、有限阶 polynomial，或丢弃隐藏模。

在生成元上，L_λ=T_λ^-1 L T_λ，∂λ L=[L,D]。若 L=Δ+b·∇，d=½Pφ²，则
 [L,D] = (Δ d+b·∇d−d·∇b)·∇ + 2 Σ_ij (∂_i d_j) ∂_ij.
必须保留 diffusion/Itô commutator 及实际 active b 的 mixed current commutator。只改 readout、只变漂移、沿用固定 Gaussian 噪声等，都会破坏这条全历史 Ward identity，产生虚假的混合响应。

**对 Jp 主导的直接意义：** 先前 controlled interacting readout-only p 的 mixed full-movie KL≤C(jp)²、非零静态 mixed current 都是正确的数学控制。但它们不能证明实际物理系统有非零 RG p amplitude。纯 coordinate λ 可以给完全相同的裸 readout −λPφ²/2 且全电影响应严格为零。真实物理 g 的路径变化才可能产生非零、更低无量纲本征 operator。需要把完整物理 perturbation（生成元、平稳态、噪声、真读出）投影到 modulo pure coordinate commutator 的非冗余可见方向；对 physically redundant scaling operator 也必须明确什么是相对固定 camera 的不可消除匹配，不能从裸系数直接认定。建议把此全五帧恒等式作为今后所有 Jp 数值 matching 的 exact null-control。

与时间规范审计合并：即使找到非零真正 Jp，还需证明原工程帧距在动态固定点的 relative lag，以及两台完整相机非零 short-time order；原公式并非仅由 bare readout 和固定观测预算得到。Gate D 未通过。
