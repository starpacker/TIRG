# 原 R3 隐藏三角–A c 物理重叠续证：原帧距 .004
沿用 ORIGINAL_ACTUAL_OVERLAP_ZH.md 的 original r=u=1,H=0,g=.02,SNR/geometry 原封不动，继承已存连续稳态原证书全部数学/数值/概率前提，无新增物理采样或确认，没有借用校准盒。

## 1. 一次12控制 + 原 g4 有符号密度中心
M=T=Re E[X_a X_e barX_b |X_b|²]。在旧5控制基础上一次选12个 degree≤4 的最大 Gaussian residual 贡献轨道（不按物理/正负信号重试），全生成元 exact rational 回代；方差1.1642869133614503e−9，原笼统σ pricing 区间 [−3.1503696991425e−5,−2.4872117628396e−6]。使用原协作者 upper/raw/g.json 的848轨道有符号 Wick g4，upper/raw/357.json 已保护 ||ρ−g4||₂≤.345526233362120686。按原 density_adjoint4 定义，hex字节为 lexicographic 的123模式编码，最后一列 G_I=同向词系数×重数阶乘，用精确十进制×10^12舍入；重建 g4 norm≤.189791559169243914 严格核验。对 orbit 合计源系数 b_I，Eγ[g4 Z]=Σ b_I G_I∏s_i。低阶有符号精确相加。所得 g4 均值 −1.7179785040661285e−5，radius1.1789924768404587e−5，条件严格区间向外：
**M∈[−.000028969709809066,−.000005389860272256]**。
固定旋转 B κ=−166227/337175，实际 real pair 2κM∈[5.31439343650e−6,2.85640866164e−5]。原实际 c 静态 real 2J_c∈[6.20433260e−6,2.111944188e−5]，故此固定源相对于 positive 总 signed pairing 的比值≥.25163512685（≥25.16%），残差仍可能负，不是KL比例。未达静态 dominance |T−C|<C 所需 C_L>T_U/2=1.055972094e−5，保留负结果。

## 2. 高腿真实有限帧距方向矩，严格排零
原 A c=(1,2,0)，rotate B high leg c=e+b，e=(0,1,0),b=(1,1,0)，Q=X_e X_b。已证静态 true ℓ=E[v_c conj Q]∈[−.002838698012565,−.001069343201757]。f=X_c,g=conj Q，双线性实部 F(t)=Re μ[g P_t f−f P_t g]，F(0)=0,F'(0)=2ℓ，α=q_c=47.974，β=q_e+q_b=32.948，F_d=D_c,G_d=conj(D_e X_b+D_b X_e)。逆生成元 D^- =D_0−2T，D_0=D−2U，T=v−U。无反向腿的 f,g 内 Itô contraction。第一项先 (∂+α) 传右 f，再 (∂+β) 转左 g 用 L†；第二项顺序反过来（常系数微分可交换），故精确
(∂+α)(∂+β) F(t)=Re μ[G_d^- P_t F_d−F_d^- P_t G_d]。
K(t)=(e^-βt−e^-αt)/(α−β)>0，F(h)=2ℓ K(h)+∫₀^h K(h−s) S(s)ds。
真平稳 P_s L^p 收缩足够，比较 OU 不是实际传播。D4_i=||D_i||4、D04_i=||D0_i||4、X4_i=||X_i||4、t_i=||T_i||2（上包）。D4,D04 来自原 density_history_filter/moments.json 的 sqrt(norm4_squared)，t_i=√(center.json μ2)+.015918660718898639245/√n_i, n_i=6,12,24；X4_i=(2+σ√(20/N_i))^(1/4)/√q_i，N_i=3,6,12 无向壳线，由 Gaussian 轨道方差和 density radius，向外精确开根。G2≤D4_e X4_b+D4_b X4_e，G02 同换 D04。逆向 G^- 的余项 T 只有二范；对 μ T_e X_b P_sF_d 用 (2,4,4) Hölder；另一项 F^- 有二范。因此
|S|≤[G02+2(t_e X4_b+t_b X4_e)]D4_c+(D04_c+2t_c)G2≤.440748263061116。
h=.004，K(h)≥.00340280767305023，∫K≤7.187561355348e−6（有理 Taylor alternation）。
真实有限帧距 ℓ_h=F(h)/(2h)∈**[−.002810873992535,−.0005137041651388]**。这是每条真实高腿有号中央速度条件配对，不从 aggregate B 三腿和反推。传感器 noise 对 Q(Y)=Y_eY_b 的配对均值不改（不同腿独立圆噪声），未来过去读头也中心化。原转轴等变性将 B high-leg 与 A c 对应。

## 3. 原 .004 的实际 latent quadratic projection
m_h^full(x)=E[(X_{+h}−X_{−h})/(2h)|X_0=x]，真实 latent E[conj Q m_{h,c}]=ℓ_h。原已证 G=E|Q|²∈[.0026887284485837,.0052748722896675]。A c covector W*=X_a barX_b²；原 A noisy 四边平均期望不变，完整 latent real pairing 2Re E[W*m_{h,c}]=μ_A/h∈[9.1726983420694e−6,1.5121371965366e−5]。
m_{h,c} 正交投影 Q，实际 real projected pairing 2M ℓ_h/G：
**2M ℓ_h/G∈[1.04980500733e−6,6.05715344118e−5]**，positive 总 signed pairing 的比值≥.06942524856（≥6.94%）。剩余双正交 coupling∈[−5.13988360697e−5,+1.40715669581e−5]，不能判 dominance，不等同向相机加隐藏模，不等同 noisy Q/W Gram（共同 noisy b 会产生2s_b triad correction，这里未采用）。
既有静态隐藏 quadratic channel 在原固定帧距不被真实传播完全抹去，对 A 已保护 c 方向信号仍有同号非零数学投影。latent 正交分解不是 KL 可加分量；原 IA/IB 和 log 指数判据不变，3D uniform RG/Jp 主导/Gate D 尚未证明。
