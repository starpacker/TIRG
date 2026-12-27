# A 完整电影上界：真实隐态反演的负结果、符号混合的精确剩余，以及严格全局尾部
2026-12-28 上海。原 R3–R5 独立共轭场、连续主动平稳物理；保留原真实冻结 g,H,r,u、相机 Gaussian 噪声和四段 .004 工程帧距。不购买任何新的物理观测或时间箭头确认；原零场离散 MH 账本完全独立。

## 1. 相机 A 隐态反演的实际 path-price 故障
取 R=−Tπ，全场实正交 involution，Tπ 为 x 半周期空间平移。A 的三波矢 x 分量均为奇数，故真实相机 C_A R=C_A；B 第三模为偶数，不满足。也允许围绕隐藏零模中心 μ 的 affine involution。令 b_R(x)=R_lin b(Rx)，ρ_R=Rρ。真正 forward path law P 与反演后 hidden reversed law R P^Θ 投影到实际 A 的 forward/reverse。若相应密度光滑、路径绝对连续、能量/积分可合法交换，则
    I_A≤KL(P||R P^Θ)
       =KL(ρ||ρ_R)+T [ Eρ |b+b_R|²/4 + Eρ div b_R ].
推导可直接由 Girsanov：逆漂移为 2 score(ρ_R)−b_R。真实 ρ_R 的稳态 PDE 给 |score_R|²=div b_R+b_R·score_R−Δlogρ_R；在真实 ρ 取 E L logρ_R=0，消去未知 score。若 R=id 则恢复时间熵产。注意初态 KL 不可删，也不可把 R-invariance 的 passive Gaussian 作为 ρ 的实际对称性。
进一步在冻结实际 Fourier 活动 β=gP(|∇φ|²) 下，对任意中心 μ，β_R=−β，P_R 为真实被动 P 的反演。由 Eρ L U_R=0：
    Eρ [|b+b_R|²/4 + div b_R] = Eρ [|P−P_R|²/4 − β·P_R].
中心 μ=0 时 P−P_R=2H e0，完全精确；同一项也是 Eρ |scoreρ−P0|²，P0 为零场真实被动漂移（div β=0，H 常数）。因此尝试此路径必须控制真正 score relative to P0，而不是先前较灵活、但不对称的 b_ref。
使用旧获准 152/root 静态细步长快照（全部原 SHA 核对）审计两个中心：零中心的四 gap 时间价格因大数抵消噪声甚至点估计为负，不能据此宣称负 KL；Hartree μ center 反而在真实高维下导致巨大的被动 odd drift，R5 的时间代价点约 10^7 μnat 数级，远非目标尺度。独立拟合实际 V=H e0+β 的真实 weighted antisym gauge（P0 为 reference，**无 gradient 修正以保留反演对称**），得真实 score-defect bound 结构 ||a0||≤||V−δ_P0 S||，数学拟合不使用符号。两根 R3 .817/.830、R4 1.587/1.557、R5 2.795/2.788，四 gap path-time 上包名义 R5 约 .125 nat，远高于 B 开发 witness 下界 (~10^-8 nat)。此为清楚的 negative result：不能仅靠隐藏全场反演的 path KL 作为足够紧的 A 上界，必须在真实观测条件层消除大部分不可见信息。
若 μ0 是真实零 H 被动 Gibbs，λ 为已证明的被动 Poincare gap，f=sqrt(ρ/μ0)，由 R-invariance 和 odd projection：
    H²(ρ,ρ_R)=||f−Rf||²_μ0≤ (1/λ)||∇(f−Rf)||²_μ0≤||a0||²_ρ/λ.
由此 TV≤||a0||/sqrt λ，R5 名义仍 ≥1，无有用界。切不可用 Hellinger 直接上包 endpoint KL。

## 2. 相机符号混合的完整路径补偿项（精确）
令 bσ=P0+σV，ρσ 为实际两种驱动真实稳态（σ=+1 是原模型，ρ−=Rρ+）。μ0 零场被动稳态路径 Q0 可逆；相机 A 对 R 不变，故两个 sign 路径 Pσ 的 A 电影相同。定义隐藏混合 M_F=(P++P−)/2，M_R=M_F^Θ，两个路径初态均为 ρ_e=(ρ++ρ−)/2。相对 Q0 的真实 full path Girsanov likelihood（只在合法绝对连续域）:
    Lσ=wσ(X0) exp[σ(C−D)−A],
    C=1/2 ∫ V∘dX, D=1/2 ∫ (div V+V·P0)dt, A=1/4 ∫|V|²dt,
wσ=ρσ/μ0。这里 div V=0。令 w_e=(w++w−)/2,w_o=(w+−w−)/2:
    L_F=e^(−A)[w_e(X0)cosh(C−D)+w_o(X0)sinh(C−D)],
    L_R=e^(−A)[w_e(X_T)cosh(C+D)−w_o(X_T)sinh(C+D)].
C 为真正时间反向奇泛函，D 为偶。cosh 差恰为 −2 sinh C sinh D；相机 A 观测层严格消去任意奇驱动项，但 w_o 与真正 reference-path 条件矩仍需控制。不能把 cosh 展开第一项当成固定有限 g,H 证明。
另一无近似端点消元形式：joint F(σ,path)=Pσ/2，Qflip(σ,path)=P_{−σ}^Θ/2。它们的 path 边缘分别 M_F,M_R。链式 KL 给
    D(M_F||M_R) = KL(ρ||ρ_R)+T C_R−E_{M_F} KL(π_F(σ|path)||π_Q(σ|path)).
π_Q 初始 posterior 权重 π_Q^0(σ|x0) 与 π_F^0 对调。用条件变分 witness fσ(x0)=log(π_F^0/π_Q^0)，
    I_A ≤ D(M_F||M_R) ≤ T C_R+ E_{M_F} log A0,
    A0=Σσ π_Q(σ|path) π_F^0(σ|x0)/π_Q^0(σ|x0).
端点 KL 在完整上包的变分中代数消掉，剩下真正 **path posterior** 项。E_{M_R}[A0|x0]=1，但不能把 M_R 下的均值当 M_F 下的均值，不能断言后项为零或负。若能证明有限电影条件 sign posterior 的这一代价足够小，才可能完成 A 的 tight 上包；当前无该界。上述结构与原 MH sign-variable 条件 covariance/negative contribution 账本的物理区别一致，但连续 path Girsanov 不直接用于离散 acceptance。

## 3. 真正实际模型的严格全局 confining Lyapunov 与电影 KL 尾部
此次不依赖 stationary plug-in 的部分。设 R=||φ||_L2² 为 engineering 全场真实 Fourier 正交范数，Kmax=max retained K，N 为实自由度，D=1，实际 active drift β=gP(|∇φ|²)；P 为正交 Galerkin projection，真实有限模 cubic 保留。周期场积分分部
    2<φ,β>=−g<φ²,Δφ>,
    |2<φ,β>| ≤ |g| ||φ²|| sqrt(Kmax)||∇φ||
               ≤ ||∇φ||² + (g²Kmax/4)||φ²||².
所以真生成元
    LR ≤ 2N − ||∇φ||² − 2r R − κ ||φ²||² + 2|H| sqrt R
       ≤ 2N−2rR−κ R²+2|H|sqrt R, κ=u/3−g²Kmax/4>0.
这利用了活动只消耗有限部分真实 gradient/quartic confining energy，不用 Gaussian 稳态假设。全模模型非爆炸；扩散非退化且一致 Lyapunov 有唯一不变密度。取 2|H|sqrt R≤h(1+R)，以参数保守有理数上包，得 Eρ R²≤(2N+h+(h+2r_−) Eρ R)/κ，结合 Jensen 得真实总体二阶矩上包。
进一步取 W=exp(θ R²)，θ=κ/16。chain rule 给
    LW≤θ W [ (4N+8)R+4h R^(3/2)+4r_− R²−(2κ−16θ)R³ ].
令 x=sqrt R 后括号为一个实系数 sextic；找有理阈值 x0 使括号≤−1，此后与 x⁶ 的比值单调下降。对 [0,x0] 用有理区间网格向上界定 W*(bracket+1)，并以 2^k≥positive factor、ln2<.693148 给严格 log Eρ W 上包。由 Dynkin localization 和 Lyapunov / invariance、Fatou 得 Eρ W≤C/θ。这里全部系数、截断、ln upper 使用保守 rational；没有用静态样本估算真实尾数。
严格 latent single-frame tail Pρ(R>L)≤exp(log EW−θ L²)。现在真实五帧 detector Gaussian（30 real dims）白化 Y=Z+G，G∼N(0,I30) 独立；Z 为真实完整 latent camera movie，平移不变稳态给 E Z=0。实际 q(y)=E Gaussian(y−Z) 由 Jensen 下包，p(y)≤Gaussian peak:
    log(p/q)(y)≤( ||y||²+E||Z||² )/2.
令 c=max(2/NOISE_complex)，Z²≤cΣ_{j=0}^4 R_j。若所有 R_j≤L 与 ||G||≤s，则 ||Y||≤sqrt(5cL)+s；因此全电影该圆球之外 KL 积分的上界可由联合尾事件、Cauchy 对任意跨帧 R_iR_j 尾、E R²、Gaussian χ² tail 与独立噪声公式组成。这里无需假定各帧或隐态独立。脚本输出严格解析公式与保守常数；数值指数为常规 display 近似，不将下溢取零。该尾部上包并不直接控制紧凑核心。

|R|κ|E R upper|E R² upper|log E exp(θR²) upper|L=100,s=20 白化半径之外 KL 尾 upper（nat）|
|---:|---:|---:|---:|---:|---:|
|3|0.32523|31.3915|985.4267|42.1129|7.099e-29|
|4|0.43364|39.8469|1587.7730|82.5046|3.361e-33|
|5|0.54206|55.8207|3115.9459|194.3289|5.346e-25|

白化半径约 2134.5，极保守（尚不适合直接全空间积掉 compact core）。R5 全电影远尾首次可以获得不依赖经验样本的实际模型解析上包 <10⁻²⁴ nat（保留常数显示误差裕度）；这不等于 A 总 upper。下一步把严格尾部与真正条件密度分母、紧凑核心的 dual residual 联合，或在真实相机边缘建立更局部的 Lyapunov，避免极大的球。
