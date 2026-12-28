# 真实 R3 四步环流：固定参考衰减双试探的 signed residual 一步项

范围：原真实物理 R3 h=.001、冻结三腿 c、源 ν precision K+1.8、自伴随可逆实际 K。**无新物理、无阈值变化、未证明全四步或 Gate D。** 独立本轮只证明 18 个一次签名 residual 与固定双试探的合计下界；主项 C_reference 来自已经独立严格的一步参考衰减证书，真实双试探 propagation residual、交叉 EJF 及完整启动准备必须另付。

## 1. 零模边缘 density comparator（早于新 L4 comparator 的独立补充）
静态冻结 T 仅依赖122个非零 Fourier modes（断言每个 f 的二次腿非零，f 的零模梯度消失）。用共同非零场 φ 和两个独立零模 u,v 作 two-replica 边缘平方 Eν_nz(Eν0w)^2，不将零模全部 density 变化归入 T covariance。
目标 a=1.8，变更积分参考 b=2.8(非零), c=2.3(两个零)。A=(a+b−2)/2,B=(c−1)/2,V=Σnz s+1/c。center log mean d=AΣs+2B/c−V²/4，
v2=2[(A−V/2)^2Σnz s²+2(B−V/4)^2/c²]，
v4=(avg C_total^4+avg C_shared^4)/12（独立两个零模式、共同非零场的 fourth chaos Wick）。radial Jensen 下 max log=3 max(A,2B,0)^2。exact rational covariance + directed Taylor2 gives marginal squared weight≤1.103570219029, CV≤.592452838512, accepted T≥.000918577327238（旧 .0007009045714）。独立 agent 随后更强全场 exact L4 comparator CV .35095609；本零模结果不取代它，保留可复现。文件 mh_weak_B_static_zero_marginal.py / MH_WEAK_B_STATIC_ZERO_MARGINAL.json。

## 2. 冻结 reference damping 和双试探
取 d_i=1−h(K_i+1.7)，d_a=d_p d_q，d_b=d_r；A_j=d_a^j a，B_j=d_b^j b **exact rational**。对真实 wanted C_J=Σ_{j+l=3}<K^j a,J K^l b>，有
C_J=C_ref+Σ_i[<e_i,D_i>+<G_i,f_i>]+Σ_{j+l=3}<E_j,J F_l>,
其中 e_i=K A_i−A_(i+1)，f_i=K B_i−B_(i+1)，D_i,G_i 是真实 canonical 双递推。选用固定 Galerkin K,J 8351 matrices 产生双试探 Dtilde,Gtilde（仅确定性线性代数，原物理不改、不重新优化试探、不使用 held）。源 NPZ SHA354f7abfa8e7b692f869e7c7a375e4acb130f1e868d2897aac148f6e3d73e10a。D/F 系数按实际 binary64 值冻结为有理；public Gaussian v=1/(K+1.7) 的 normalization 用准确有理 sqrt；A/B exact powers。export raw polynomials fixture 与原 charged feature 计算误差 ≤6.95e−18。每腿 3 步、两类 residual，合计18条。历史 empirical AA/OO dual 先前独立试验 lower−4.03825e−6，不和此 reference-damping 试探混用；其高 η3 exact memory 试验 OOM，保留保守界与失败，无新采购。

## 3. Exact signed bilinear Dirichlet 代价
实际 accepted edge M=pα。对任意固定多项式 g, A_i:
Re<e_i,g>=Re< A_i−A_(i+1),g>_μ−.5 E_p Re(ΔA*Δg)+.5 E_p β Re(ΔA*Δg).
这里 density p 是真实 μ q，β=1−α，不把 K 换成 Gaussian。对18项先以冻结 c 合并为 S_source(x)−.5Eη Q(x,y_t)，Q=Re Σ c ΔA*Δg；Q 对交换 x,y **严格对称**。将 y_t=x−hG+η 写成 y_l=(1−hQ_op)x+η 与 e=−hΠx³/6，分三项：
reference signed conditional source polynomial、actual-minus-linear mean shift、真实 rejection。
参考 conditional expectation via EΔAΔg=(Q0A−A)(Q0g−g)+Cov_q(A(y),g(y))，cov 仅噪声 cross contractions，全部 signed coefficients 合并。源 polynomial 和 joint Q 在 **全48 signed permutations** 投影后再 Wick，不是数学积分节点仅取四方向。实际 μ、q、K、J 与空间群 commute；任意固定双试探相同地轨道变换，canonical expectation 等于投影 expectation，引用冻结 witness 权不变。故可减少真实 variance，而不删物理项。

### 结果
canonical 参考 source mean−2.37828618706e−8；物理投影 mean unchanged，guarded interval −2.37942454142e−8..−2.37714783270e−8。投影后 variance：
 degree2 6.72744098895e−14; degree4 9.10694239047e−13（原 canonical 5.8117359e−13、8.1111906e−12）。CV=.350956091196209 gives reference physical lower −3.708629604741e−7。

Joint Q 的 H0–H6 全部 exact Wick，分别对 source and proposal-noise chaos，H0 source0 variance6.2550050e−12、source2 2.0692516e−12、source4 1.2664091e−14；H1 source1 9.65838e−14/source3 7.29101e−13；H2 source0 2.84184e−13/source2 8.55186e−12；H3 source1 6.97593e−13；H4 source0 1.75732e−14；H5/6=0。Gaussian L2 ≤4.32594895e−6（canonical2.977436e−5）。

实际 e shift 用已独立认证的频率 block flatten operator：把一个 η Wick coordinate 扩展为 source e1/e3 的 rank-one频率块，分别 r source contractions，operator norms directed exact s convolution（h=1/1000）。对已经 signed/投影后的整个 polynomial 执行 finite Taylor shift，而不是对18候选单独付范数。actual joint Q Gaussian L2≤4.755852401e−6。第一 shift signed source mean Eν 为1.09962347e−8（upper1.09962810e−8），exact 已冻结 H1 Wick coefficient 与 e1/e3 contraction：d1乘−hΣs*s_i/2；d3若 total wavevector=−η_i 则 −h∏s；空间投影不改此 rotational invariant mean。centered first norm≤2.471868e−7，higher mean upper3.447658e−8, centered upper9.377530e−8。带 CV transfer 的实际 physical shift price≤8.256779e−8（含.5）。
 
### 真 rejection 的对称平方改进
p'=p swapped, S=(p+p')/2, γ=|p−p'|/(p+p')。因为 Q(x,y)=Q(y,x), E_p βQ=E_S γQ，E_S|Q|²=E_p|Q|²。点对不等式 (p−p')log(p/p')≥2(p−p')²/(p+p')，而 D(p||p')=D(p'||p)，故 E_S γ²≤D(p||p')/2；原严格 KL upper .00883191115549 保留。相较未用对称时 E_p β²≤D，有确切√2收益。用 source density cap exp(.96)/Z_1.8, Zlo=.9037998246297136，physical rejection price≤2.686186e−7（含.5）。
 **18 actual signed fixed-dual corrections total lower −7.220493e−7**。这严格支付了固定试探的真实 K bilinear signed corrections，不是完整 C，真实 D_i−Dtilde/G_i−Gtilde 及 EJF cross term 尚未支付。

## 4. deterministic residual 的实际 Dirichlet 支撑
另行构造 r_b=.7 x_r−Πx³_r/6，r_a=d_p x_p r_q+d_q x_q r_p，真实 unadjusted proposal 一阶 deterministic residual e_det=h r；不包含 h² r_p r_q 或拒绝部分。Exact rational normal-order source/noise polynomial y_l→actual mean shift，用上节 tensor conversion。真实 D_K(h r)=.5 E_M|h r(y)−h r(x)|²≤.5 cap * Gaussian joint exact-plus-shift norm squared。每三腿：
sqrt D_K(h r_a)≤[5.0870811,6.4154361,7.6575690]×10⁻5，
sqrt D_K(h r_b)≤[1.3489005,1.3071357,1.1939539]×10⁻4。
L2/L4、反向传播 spectral 价格可读 MH_WEAK_B_FOURSTEP_DETERMINISTIC_DIRICHLET.json（script 同名）。例如 i=1,2,
||(K^i−d^i) e_det||₂≤ sqrt(2 D_K(e_det))+(1−d^i)||e_det||₂,
从谱 λ∈[-1,1] 的 |λ^i−1|²≤2(1−λ)。这仅为未来 residual budget 支撑，不与 signed correction double pay。
另有 canonical 一阶 deterministic static J_c correction source mean−.10661859、variance .22505478（规范 h²系数），早期诊断用 MH_WEAK_B_FOURSTEP_FIRST_STATIC_FIXED.json（未修复旧文件不可用）；原 exact full signed dual residual 线路已包含对应 contribution，不能重复支付。

## 5. rounding 与执行边界
C++ raw source/conditional covariance和 source/noise Wick 正常精确 pairing multiplicities。Python export mp60 计算精确 binary64 trial coefficients/rational sqrt，写40-digit decimal+absolute mass；误差远小于1e−8 guard。C++ long double≥64 significand, IEEE round nearest, -fno-fast-math -ffp-contract=off；guard absolute mass1e−8，正平方和再1e−8，float display 向外；每例总次数约10^4–10^5，完整 orbit后<1e6；源方差复算额外1e−6输入 guard。mpmath.iv45 有向 sqrt/乘法，source exact convolution Fraction。文件 SHA256 见同目录。No new physical samples, no Git write by this subagent. 真实 four-step positivity depends on remaining propagation/error/preparation, not claimed.
