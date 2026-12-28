# A/B neutral pair 的真实功率时间箭头：质量消去、共用 geometry 与 exact d×active 源
2026-12-28，无物理积分、无确认、未更改固定原五帧 camera。这里针对长期未知的 m=0 竞争通道，而非把最小 winding m=1 预设为主导。固定实际三维连续稳态和 ±g partner（+H 与 −H 的 parity calibration 保持原定义；原 H=0 是同一特殊情形）。以下 L0 取真正 inversion-even 的被动生成元；若 H 不翻号或非零 H 放入 L0，则相应 parity 简化不成立。对独立非零 H 校准，须将物理 sign-paired H 项归入 B 或单独保留。

## 1. 原同壳相机的共用边缘：不是只比较 winding
原 a=(1,0,0), b=(-1,-1,0), A third c=(1,2,0), B third d=(2,1,0)。若实际 physical stationary law 与原白化读头在 cubic spatial permutation 下 equivariant（原 isotropic generator 与唯一稳态，独立同壳 detector），x↔y 固定 b 并交换 c,d。因而两相机 (b,third) 的**完整五帧边缘概率律**完全相同，包括正反时间及噪声，不仅同阶矩。两相机 (a,b) 也完全相同。a 与 third 的内积幅值 1 vs 2；没有 cubic 映射同时保留 a 和这两个 third 的相对方向，不能从同壳推断 (a,c)/(a,d) 相同。

对各 mode 整条电影各自作相位 orbit quotient（数学统计量，仅删除 *global per-mode phase*，保留全部相对时间相位与功率），A/B 的非零 total winding 均被平均；raw m,D 的 orbit law 给出的 KL 不等同于 f=D/√m 的 n sector energy，不能偷换。neutral orbit law 的 (a,b) 与 (b,third) KL 仍严格共有。对共同 b 历史条件，三模 KL 用 chain rule 写
 I_neutral = I(b) + E_{P_b} KL(P_{(a,third)|b} || Q_{(a,third)|b}).
但两 conditional marginals P_{a|b},P_{third|b}（及 Q）各相同，不保证 joint conditional coupling 相同：A/B 差异可完全通过该联结产生。不能减去两共有 KL 就宣称残差正或小；pair KL 和 triplet KL 不加性。这个定位保留全部真实 hidden dynamics。

## 2. 真实双功率观测的瞬时有向项
两个不同非零复 Fourier modes k,l（彼此非共轭），S_k=|X_k|²，F=S_k−E S_k，G=S_l−E S_l。真实 L=L0+B，
 L S_k=2−2(K_k+r)S_k −(u/3) Re(bar X_k (φ³)_k)+2g Re(bar X_k U_k)
U_k=(|∇φ|²)_k; H uniform 不直接作用于非零 k。不同模式 Dirichlet overlap Γ(F,G)=0 点态，所以真实 stationary ∫L(FG)=0 给 <F,LG>=−<G,LF>. 定义
 M_kl=½<F LG−G LF> = <F LG>.
这是实际物理 moment 的短时间导数；正负交换 k,l 翻号。直接代入：
 M_kl=(K_k−K_l)Cov(S_k,S_l)
       −(u/6)[Cov(S_k,Re(bar X_l (φ³)_l))−Cov(S_l,Re(bar X_k (φ³)_k))]
       +g[Cov(S_k,Re(bar X_l U_l))−Cov(S_l,Re(bar X_k U_k))].
**共同 bare mass r 和 Ito constant 精确消去**，但 actual conditional thermal/active cross covariance 未消。没有假定 weak g、Gaussian steady 或真实 Markov readout。

对于独立 additive circular Gaussian detector，固定公开 normalization/gains 下，功率 U^obs_k=|Y_k|²−E|Y_k|² 的 conditional mean 等于 F (再按同读头增益常数换算)。跨 mode、frame 独立噪声使 E[U^obs_k(0) U^obs_l(h)]=E[F(X0) G(Xh)]。故原两帧的有向功率差的一阶导数确为 2 M_kl，属于真实五帧中 *m=0* 的可观测方向。不能用导数非零替代 frozen h 下的有限-gap nonzero：下一阶 remainder 仍需实际 L² 或 semigroup bounds。若 M_kl 在某同壳 geometry 分支中独立存在，保留它不因 A 无三次 resonance 而禁止。

## 3. 该 neutral 通道的正确定向价格是双真实 source，不是未受 parity 抑制的裸 J
原 H=0 partner: L±=L0±B，ρ_s=(ρ+ +ρ−)/2，d=(ρ+−ρ−)/(2ρ_s)。功率 F,G inversion-even，故其真实 centered means 在 partners 完全相同。记 ψ=F L0G−G L0F（even），ζ=F B G−G B F（odd）。被动 Gibbs μ0 对 L0 对称，μ0(ψ)=0。即使当前 F,G 是按 actual means 去中心，也仍有该被动对称恒等式。选真实 passive Poisson L0 h=ψ，偶 h（可减去 μ0 mean）。在已证 finite-R 合法 domain 下，stationary two parity equations:
 <L0h>_ρs=−<d Bh>_ρs, <ζ>_ρ+=<d ζ>_ρs.
因此 exact
 **2 M_kl = <d, ζ−B h>_ρs.**
而 odd stationary equation 的真实 duality <d,L0 q>=−<Bq> 可再次应用于奇函数 ζ−Bh（passive mean zero），给 **2 M_kl=−<B q>_ρs**, L0 q=ζ−Bh。此为 exact fixed-drive source decomposition, not perturbative Taylor expansion: ρ_s,d,h,q and centered means 属实际模型/实际参数，B 已包含全部固定 active drive。两次 B 并不自动意味着独立 p_R J_R；source-specific inverse overlap 尚须真实支付。不需全场 d 小，也不把 passive Gibbs 当成 actual steady。

由真实 cubic geometry，M_{bc}=M_{bd}，M_{ab} 两相机共有；M_{ac},M_{ad} 尚无等价关系。可将这两条不同 geometry 的 ψ,ζ 带入同一 actual stationary parity dual，构造独立的可证伪有号检验；原固定 physical protocol 及五帧不变。若能证明在整个 retained radial/angular sector 上的 d·source uniformly ≤p_R J_R ξ^{o(1)} 且给真实 lower，才支付 K_* ratio。单个瞬时 power-arrow 证书或 common pair equality 都不足以排除高阶/跨三模 conditional coupling。未证明任何跨尺度 power coefficient、Gate D 或 θ。无新物理积分。
