# 免全局谱隙：Gaussian Hodge 张量转移到真实 quartic Gibbs 的精确通量证书
2026-12-28 上海。原 R3–5 实际被动势 r,u、原相机；积分为已知势的数学 QMC，未新增任何实际物理轨迹和时间箭头。实际连续主动与零场离散 MH 分开。

## 1. 不需要任何全局谱隙的 primal-dual 误差上界
以工程真实被动 μ∝exp(−U) 和 D=1 表示，δ_μ F=μ^-1 div(μ F)，Lp=δ_μ∇。真实任意反对称张量 S_ij=−S_ji 定义
    (δ_μ S)_i=Σ_j [∂_j S_ij−∂_j U S_ij]，
则 δ_μ δ_μ S=0 **逐点成立**（两个偏导对称），不依赖低/高 gap，不依赖 Gaussian 近似。
对 low radial f 与 closure c，W=f∇c−c∇f，h_p=δ_μ W。任意 primal Poisson trial ψ，R0=h_p−Lpψ。任意 dual χ，Rχ=V*1−Lpχ=−δ_μ(β+∇χ)，β 是真正主动漂移。取两个任意反对称张量 S_p,S_d，定义实际通量剩余
    q_p=W−∇ψ−δ_μ S_p，
    q_d=β+∇χ−δ_μ S_d。
由真实被动 Dirichlet 分部，严格 ||R0||_{H^-1}≤||q_p||₂，||Rχ||_{H^-1}≤||q_d||₂。B 的真实 nonperturbative-u **weak-active signed coefficient** K_B 于是
    K_B^trial = Eμ[(β+∇χ)·(W−∇ψ)]，
    |K_B−K_B^trial| ≤ ||q_p||₂ ||q_d||₂。
这不是 global Poincare × 普通 L² defect，亦不需要条件 bbar spline。这解决上一轮极松的 1/gap 计算代价。纯均匀共轭场是梯度；弱一阶方向响应中其精确贡献零，所以 B 只计算真实 gradient-square active β，而没有把 H 势误作不可逆驱动。

## 2. 构造解析 Gaussian antisymmetric tensor 并原样转移，无需解实际高维 Poisson
Gaussian 参考 μ0，rates a_i>0，δ0_i=∂_i−a_i x_i，H0=−Σ δ0_i ∂_i。对任意多项式 Gaussian divergence-free flux F0，解每个分量
    U_i=(H0+a_i)^−1 F0_i，
可由有限 Wick chaos 本征值或三角单项式解出。定义 S_ij=∂_i U_j−∂_j U_i。由 [δ_j,∂_i]=a_i δ_ij 和 H0 δ_i=δ_i(H0+a_i)，δ0 F0=0 ⇒ δ0 U=0，故
    Σ_j δ0_j S_ij=F0_i。
转移到真实四次势后，δ_μ S=F0+S(b_p−b0)，依然**精确 divergence-free**。这就是用已知 Gaussian Girsanov 参考构造实际 quartic 的确定性 Hodge gauge，却不将实际 Gibbs 换成 Gaussian。

Primal：Gaussian ψ0 的 OU Poisson 解析解已知，F0=W−∇ψ0 在 Gaussian 下精确无散；低 6 维 monomial inverse 求各 S_p，代数逐项核对。
Dual：active Fourier quadratic 三元组按 Gaussian rates 加权得到精确 cubic 梯度部分，F0=β−G_weight−Gaussian residual mean (零模常量)，其 Gaussian weighted divergence 严格为零。对每个 triad Wick 二次系数除以 a_p+a_q+a_l 形成 U；S_d 作用在任意全场方向 d 等于 J_U^T d−J_U d，通过真正 Fourier pair sums 直接计算，无需 N×N 密集矩阵。R3/4/5 实正交全坐标 deterministic divergence identity max errors 8.88e−16、9.77e−15、2.66e−14。
所以两个 residual flux 初值都是 -S δb_p（真实被动与 Gaussian drift 的差），而不是整个大逆生成元残差。附加低 closure 多项式与真实对称 cubic/quintic 梯度只在另一个 512 节点已知 Gibbs 数学积分规则优化 L² 通量，任意系数都保持真实公式。固定后两个留出根用 512、1024、2048 节点 refinement，不拟合实际 time-arrow。

## 3. 实际 interacting passive 弱系数的定量结果（尚非总体积分证书）
真实 2048 节点数学积分代入，冻结 512 训练梯度。旧 conditional high 误差约 R5 .56–.88，本轮真实 inverse-energy flux product 进一步下降至：
| R | B 两规则三对：product 范围 | nominal abs(coeff)>product |
|---:|---:|---:|
|3|.0107–.0124|6/6|
|4|.0333–.0375|6/6|
|5|.0920–.1092|6/6|
B 原相机三径向/中性闭合弱 active signed coefficients 恢复 18/18 符号 (-,-,+)，R5 两根分别 (-.12520,-.17708,.35857)、(-.15324,-.22566,.32287)，最小 nominal 系数/包比 1.262。注意 **真实已知被动 Gibbs 的数学严格误差公式 + 未经严格封闭的积分矩**；尤其 R5 1024→2048 有 .09–.107 的点值波动，某些 margin 只有 .026，因此不能把 18/18 名义通过称为总体非零正式 PASS，也不能当作完整有限驱动电影 KL。

## 4. 真实有限驱动 static signed curl：进一步消掉真实 invariant score
对实际稳态 ρ，L=Δ+b·∇，j=b−∇logρ，β=b−b0（包括实际 quartic 和 active；其 curl 只有 active）。J(f,c)=Eρ j·W。在确切 Gaussian gauge W=∇ψ0+δ0 S 下，
    Eρ j·δ0 S = −Eρ S:∇β − Eρ j·S β。
证明：对 j 分部，∇j 的 score Hessian 与任何 antisymmetric S 收缩严格零；密度比 score =β−j，j·Sj 逐点零。这给出完全真实、有限驱动、score-free 恒等式
    J(W)=−Eρ S:∇β + J(W1), W1=−Sβ。
如果再次对 polynomial W1 作 Gaussian Hodge 分解，可逐级把实际方向矩变成显式 curl 与新的残差通量；不是事后改物理或弱 g 截断。初次实际旧无序静态评估 B 的 explicit curl R3约 (-.20,-.21,+.42)，R5约 (-.15,-.17,+.34)，方向符号一致；A explicit curl 很小，但全场真实 j×残差上包仍然远大于 B/A 信号（R5 约 2–5），故不能仅凭 curl 宣称实际有限驱动 J 的严格非零。实际 A 第二次插入尤其需要这个递归或更细分的 actual conditional flux；Gate D 未通过。

## 5. 同一弱系数的额外 curl 积分分部：抑制剩余积分方差
K_B^trial=E[j_trial·(δ_μ S_p+q_p)]，χ 的梯度与 δ_μ S_p 正交，故同一精确 trial coefficient 也可写为
    Eμ[−S_p:∇β+j_trial·q_p]。
这是两种数学等价积分表达式而非换试函数。R3/4 的独立 2048 节点规则上用后者，QMC 点值两根更一致；全部 nominal 仍分辨，原 flux product 不变。R5 的直接通量公式已经 6/6 nominal，curl refinement 若在本轮资源结束前未完成则保留待补，不将此误称为严格积分误差已封闭。下一步对实际 finite-drive 做第二层 S1 Hodge 构造与缩小剩余，而不是再次依赖全场 current。
