# 夜间并行轮 17：最深负质量窗首次取得真实 full active 高壳有号恢复余量；B 相机固定驱动的解析时间箭头

**Gate D OPEN。** 原零场固定驱动最深 τ≥−.234 过去的全 active prescribed-complement direct return 证书甚至 β=1 都未闭合。这轮使用真实 projected quadratic source 的更强界，严格通过 β=.845、M0>.002；β=.9、M0>.010。仍非真实 endogenous 全部历史 feedback 的证明。另建 B 相机固定物理驱动真实时间箭头的 generic-lag 非零定理和低历史自适应熵的可验证上界。纯解析/整数区间，零新增物理积分。

## Gate 1 — actual high source 必须用真实高波段 projection，而非整个 Y

沿 immutable 826822c 的 exact full active retarded+adjoint response identities；P_H 为原波球内 |k/R|≥β 的同时高并集，prescribed complement 不变。f 是该实际 weighted regular critical slice 的归一化时间/样本标签；所有 z,Q,G,A_grad 下标 f 省略。原 direct return B_dir=〈B−D_a,T B〉，B=f P_H X²/6，D_a=2afP_H KX，T 为**完整真实 active** 高 tangent retarded inverse。M0=Λ−B_dir，e=M0−τ。原 exact energy 的必要式仍成立：
```
(1+k2/(4θ)) e ≥ (1−θ)x² + (1−3k2/(4θ))p²,
k2 = 24 a² / [9−t/β²−6a²(1−β²)], t=−τ,
p²≥6e²/z, x²≥(z−6e)^2(9β²−t)/Y_H,
Y_H=E_f||P_H X²||².
```
这里以 Y_H 代替原 826822c 使用的全未截断 Y=Q−z²，完全合法，因为原 x bound 只通过 ||B||²=Y_H/36。H 不含 zero mode，故 Y_H≤Y。但由真实 Fourier Parseval,
```
Y_H ≤ β^(-2) E_f||D(X²)||² = 4 A_grad/β².
```
这是实际 high source bound，不要求 high modes 独立或 Gaussian。ROUND12 true square cancellation R=−PX³/9+aβ_field 得
```
C0 A_grad ≤ (2t/9)Q+(2n/3)z−5a² G²/9, C0=6−9a².
```
ROUND13 true 〈X,R〉=9G−tz−Q/18−n 的 Gram 再改进。令 r_X 为上述内积，利用 E||R||²≥r_X²/z。对 Q **完全平方**（不丢掉 joint structure）：
```
C0 A_grad ≤ (2t/9)Q+(2n/3)z−5a²G²/9−r_X²/z
            =36tG−4tn+(2n/3)z−5a²G²/9−(r_X+2tz)²/z.
```
再用真实 radial balance 9G=n+tz−Q/18+aL_grad，|L_grad|≤sqrt(A_grad G)，Q≥z²+Y_H。于是对于任意先取得的 A_grad upper A0、G upper G0、G lower g，
```
Y_H ≤ [4t² z−(2t/9)z² +4ta sqrt(A0 G0)
        +(2n/3)z−5a²g²/9] / [C0 β²/4+2t/9].
```
在同一实际 mass/mean/spectral moment joint box 中同时取三条 Y_H upper 的最小。无需假定完整 force D 有人口上界。严格 actual z≤7.71,Q≤59.38,G∈[.344,.526],Λ≥.098, J0>.025；共享 Fisher trace dual 1024 conservative outward grid 用实际 lower j,g，radial EPS 上界与 m²≤min(z−j,8(Λ−.025))。所有符号、θ(>3k2/4,<1) 和 e∈(0,t+margin] 最小值均纯 BigInt interval；失败箱保留。

|最深 τ≥−.234 | 假设 M0≤margin | verdict |
|---|---:|---|
| β=.90，只有 gradient projection | .002 | excluded |
| β=.88，同上 | .002 | excluded |
| β=.86，另加 completed square | .002 | excluded |
| β=.90，另加 completed square | **.010** | **excluded** |
| β=.845，joint radial/gradient bound | **.002** | **excluded** |
| β=.840，joint bound | .002 | not excluded |
| β=.90，joint bound | .015/.020 | not excluded |
| β=.88，joint bound | .010 | not excluded |

最后复算 β=.845 153 boxes，53 strict necessary-inequality exclusion、24 moment-infeasible leaves，min rational contradiction .00325547；β=.90 margin .010 157 boxes，min gap .00187496。附完整代码及正负日志。β=.845 对应 sphere-shell 体积分数 1−.845³≈39.66% 的最高波段。**最深负质量窗中这一整个 simultaneous high union 的完整 active direct response 无法完全取消 λ restoring**，留下 >.002；最高 β=.9 仍 >.010。这不是零反馈、不是把 high contribution 逐壳拆开；所有 active 输入与输出复发都来自 826822c 的 T。注意原真正 regular slow critical feedback 还包含所有更低模式及 endogenous low-history correlations；不能用此 prescribed-complement inequality 宣称无临界点。真正 critical family 或其排除仍待证。

## Gate 1 / 3 — 去掉低历史离散 net 的适应性难点：实际信息量而非假设白噪声独立

e249fa6 的 deterministic bounded complement high-map uniform concentration 证明适用于物理 high minimum radius≥.19 的真实 same-complement contraction（数学对照，不是新实验）。用其全局 Lipschitz 截帽标量 force functional F(ell,W_H)，bar F(ell) 为独立 Gaussian high innovations 下的均值。对每个 deterministic admissible ell，F−bar F 的 Gaussian variance proxy ≤C/V，故存在 c,C' 独立 R，使
```
E_{Gaussian W_H} exp(c V [F(ell,W_H)−bar F(ell)]²)≤C'.
```
对实际相关的随机 ell,W_H，用 Donsker–Varadhan entropy inequality 与条件独立 product reference（给定 initial X0；W_H 真实是从 initial 开始的独立 Brownian）：
```
E_actual |F(ell,W_H)−bar F(ell)|²
     ≤ [I_actual(ell;W_H | X0)+log C']/(c V).
```
此处 bar F 对确定 ell 的高 map 初始条件固定；若依赖 X0 则条件化后同一证明，需 uniform clamped cap。若实际 ell 被截帽或不在 admissible bounded class，先对确定性映射后的 ell 使用 data processing；要转移回真实 scalar force 还须支付 actual good-event bad cost 和 old high-seed forgetting。**仅对 surrogate 的 L² 界无额外 net 假设**，不能把整个 active posterior 当成 Gaussian。

actual low path ℓ 的 SDE 有原 low Brownian noise 2/V，future W_H 与 X0、W_L 独立。对任何 admissible 仅用 X0、ℓ过去的闭合 drift g_t，构造数学参考法仅替换 low drift 为 g（保持 high equation 与 Brownian covariance）；局部化 drift change 的真实 joint KL 给
```
I_actual(ℓ_[0,T]; W_H | X0)
 ≤ (V/4) E_actual∫_0^T ||b_L(X_t)−g_t||² dt.
```
理由：参考 law 中 low autonomous path 只用独立 low Brownian 与 X0，故条件 joint product；高 Brownian 边缘在两法相同，KL chain rule 包含目标 conditional MI，剩余 low marginal KL非负。以实际 static conditional drift g(ℓ)=E[b_L|ℓ]（若使用 admissible approximants）则 unweighted stationary bound 为 T D_L/4，D_L=V E||b_L−g||²。也可用真正 causal low filter 作为更强 reference，只需确保其 reference law 的 well-posedness。此上界不对已经 conditioned high noise 假定 martingale independence。

在 regular candidate 欲使 actual high correlated-noise bias o(sqrt S)，可把原 net 要求 H_R=o(χ) 改成**真实低历史适应信息 I=o(χ)**，或 stronger verifiable T D_L=o(χ)。对仅 q path，若真实 D_force bounded（未证），窗口 T=O(log R) 的 high-noise MI ≤O(log R)≪χ (polynomial critical family)。这只能去除 q path 的 noise adaptivity；绝不把 conditioning on other-low histories 后的 MI 自动等同于 q-only MI。完整 complement rank O(V)，其 D_L 与真实 conditional composite correlations 仍是本轮第一关缺口。此 entropy proof 提供直接将 ROUND16 force-rank / composite 判据与实际 history correlation 上界相连的路径。

## Gate 2 — 原真实 finite-R B 相机三帧 arrow 非零对几乎所有 lag 成立

这里不是改帧距；目的是判清原 .004 为什么不能只用短时正系数验收。ROUND10 原实际 stationary finite R 连续 M1、固定 a=.18sqrt3、B 原三不同实 cosine 模的 cubic 三帧 antisym contrast Δ_R(h) 已有严格 lim_(h↓0) Δ_R(h)/h²=2sqrt2 a S_c/(V R²)>0，独立 centered Gaussian detector 不改变该 cubic contrast。证明 Δ_R(h) 在 h∈(0,∞) 为 real analytic（每个 finite R；不声称 R-uniform）。

有限维设 U=9〈X,KX〉/2+τ||X||²/2+∫X⁴/72，D=1/V，b=−∇U+aβ_field，β_field degree 2。U quartic coercive，|∇U|≥c_R |X|³−C_R|X|（Euler 与 Cauchy），取 reference Gibbs μ0∝e^(−VU)，只作分析 Hilbert space，**不将实际不平衡 density 替换为 Gibbs**。Unitary transform u=f e^(−VU/2) 把 reversible generator 转为 negative Schrödinger H=−DΔ+V|∇U|²/4−ΔU/2。H+C 的 form norm 与 ∥∇u∥²+∥(1+|X|³)u∥² 等价。Active perturbation transformed 为 aβ·∇u+(aV/2)β·∇U u；一阶系数 O(|X|²)、零阶 O(|X|⁵)，相对 form infinitesimally bounded（r⁴,r⁵≤ε r⁶+C_ε、Cauchy and Young）。因此 closed sectorial form 生成 analytic semigroup，positive by disjoint-support truncation；在原 μ0 variables，1 属于 form domain、L1=0，且 real Markov truncation cross-gradient terms vanish，得到 conservative Markov semigroup。它与 actual diffusion 在 C_c∞ 上同 generator，finite-dimensional smooth nonexplosive martingale problem 唯一，故一致；非自伴并不妨碍解析性。

为实际 steady averaging，原 `L exp(γ V U)` 对任意 γ∈(0,1) 的 leading drift 为 −γ(1−γ)V|∇U|²+O(|X|⁵)+O(|X|²)，Lyapunov cutoff 给 E_ρ exp(γ VU)<∞ (finite R)。实际 stationary positive density 的 elliptic adjoint equation 在以 X 为中心半径 (1+|X|)^−3 的球上 rescale，drift 和 zero-order coefficients 有限 R 一致有界；local Harnack/mean value upper 给 ρ(X)≤C_R (1+|X|)^(3N) exp(−γ VU(X))（U 在球上的变化有界）。取 γ>1/2，则真实 stationary weight ρ/μ0 乘任意 fixed polynomial 属于 L²(μ0)。这支付了 reference Hilbert analytic semigroup 到**actual stationary** 多时矩的转移。

对 h>0，sectorial analytic semigroup P_h 映到 generator domain（graph norm 控制上述 form norm），因而 multiplication by any single field coordinate（degree 1）有界从 form domain→L² reference。三帧 cubic moments 是有限和 〈F,P_h(G P_h H)〉_ρ 与两帧/单帧 terms；G 最多 degree 2（同帧两因子），同一 form norm 亦控制。前后两段均在 positive time 解析；outer F polynomial actual density averaging 是 bounded L² functional。故 Δ_R(h) real analytic。near zero 非零，identity theorem 得其所有 positive h zeros isolated and countable（每个 compact interior interval 只有有限个）。

**结论：** 原 actual B fixed drive 在每个 finite R 对除离散例外的任意 physical h>0 都有非零 cubic reversal contrast，故真实 noisy time-reversal KL I_B(h)>0。不再仅限 h→0 或 weak-a。对任何事先固定的整数 R/真实 mass sequence，engineering frame 対应 physical R²h0，例外 h0 的 union countable。但**不能从 generic nonzero 断言被冻结 h0=.004 恰不例外**；也不能推出 uniform power lower 或 IA<IB。这是 structural generic positivity，不替代原 fixed-frame 验收。

## Gate 3 — generic positivity 与真正物理指数的严格区别

上述 analytic result 对任何先独立定标的 Tξ(R)>0 同样使 dimensionless lag u=h/Tξ 的例外集合 countable；它仅说明一般 clock-matched frame 不因精确偶然抵消而恒为零。它不保证固定 u 的系数随 R 至多多项式衰减，也不保证 original engineering h0 对应恒定 u（仍须真实 z=2/prefactor，或按原 roadmap 独立校准而不得事后换帧）。ROUND15 actual full EPR Θ(V)、ROUND16 current–force trade-off 与低历史 MI criterion 进一步强调真正 singular EPR / conditional camera KL / state-label information 是三个不同量。共同 J² 与 Jp renormalized dominance、真实 ξ 及 clock、fixed physical drive cross-scale ranking 都仍 OPEN。No physical protocol changes or extra integrations.
