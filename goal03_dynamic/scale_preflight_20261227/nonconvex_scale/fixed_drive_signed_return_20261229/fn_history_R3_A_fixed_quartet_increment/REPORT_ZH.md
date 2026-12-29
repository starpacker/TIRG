# 原始 R3 固定驱动、真实帧距 A 四腿增量：新有号三阶局部式与 D3 门控边界源

原始零场 r=u=1,H=0,g=.02,R3, 123 modes, h=.004；真实五帧 A 三模 a=(1,0,0), b=(1,1,0), c=(1,2,0)，四腿标签 a,c,−b,−b。仅已有受保护原 archive + 新数学；无新轨迹、无独立校准、无确认。先前真实 c 单腿全域有限 gap T∈[9.1726983420694e−6,1.5121371965365576e−5]，隐藏 Q=X_eX_b 通道联合证明 C/T≥.738112115958，D5 主导≥.5065881373。这些都不是 D3 total dominance 或 KL 份额；D3 projected C_D>4.1205727977e−7 仍保留。新内容未改善 D3 符号。

## 1　四条腿的精确有限时距平稳关系

以 f_i=X_{k_i}、g_i=∏_{j≠i}X_{k_j}，i 作为标签包括重复的 −b 两次；W_i(t)=Re E[g_i(X0) f_i(Xt)−f_i(X0)g_i(Xt)]。令 x_i=f_i(X0),y_i=f_i(Xt),Δ_i=y_i−x_i,M_i=(x_i+y_i)/2, P0=∏x_i,P_t=∏y_i。逐项展开
    Σ_i (g_i(x)y_i−x_i g_i(y)) = −2(P_t−P0)+C3,
    C3=Σ_l M_l∏_{i≠l}Δ_i.
因此平稳给 S(t)=W_a+W_c+2W_−b=Re E C3。所有非共轭同向噪声因子 Γ(f_i,f_j)=0，包括重复 b（圆复 Gaussian 自非共轭相关为零）。原独立 detector analytic polynomial 均值保持。注意不是 ΣW=0，也不是把 triple increment 设零。原 A fields.md 仅给 c 的受保护 .004 有限 gap；共享六阶 graph 的 a,b 是静态、未定号。与 B 有两个受保护 finite-time aggregate rows 不同，A 当前缺一个其它有限 gap 聚合，单个三重关系即使付价也只能分离 a+2b，不能单独定 b。

## 2　真实有号三阶局部源：消掉裸保守 drift 与 Hessian

实际复线性坐标 f_i，令 B_i=L f_i（真总漂移），v_i=B_i−∂_{−k_i}log μ。复双线性导数坐标约定 Γ(f_i,F)=∂_{−k_i}F。固定初态 x，用 y 端真实 L 展开。无 opposite pairs ⇒ L³ 四重 increment 在 y=x 为零，L、L² 三重 increment 在 y=x 亦为零。对每个 omitted l,I={i,j,k}，第三导数（先取 real）：
  E[X_l(6 B_i B_j B_k+6 Σ_{ordered i≠j∈I} B_k ∂_{−k_j}B_i
            +8 Σ_{i∈I} ∂_{−k_j}∂_{−k_k}B_i)].
此处 ordered pair 的 k 为余腿；重复 mode 仍保留标签和重数。algebra.py 对全四个 omitted case 用任意非线性多项式 drift 做独立 exact sympy 展开，全部通过。

利用实际稳态带 current 的 IBP（不是 Gibbs 假设）
    E B_i H=E v_i H−E ∂_{−k_i}H,
无 opposite pair 确保 ∂ X_l=0。对 cubic drift product 三个可能腿平均 IBP，得到 2Σ_i E[X_l v_i B_j B_k]−2Σ_ordered E[X_l B_k ∂_{−j}B_i]；与原系数6合并成4。再对 B_k 做一次 IBP，Hessian 项按两种次序精确抵消原8。于是
    **S'''(0)=Re Σ_l E[X_l (2Σ_{i∈I}v_i B_j B_k
                       +4Σ_{ordered i≠j∈I}v_k ∂_{−k_j}B_i)].**
这是真实际概率流加权式；不再以绝对 degree10 drift polynomial 直接定价。其局部最高测试阶为 degree7×v，仍包含 genuine active current 和真实 hidden drift。不能把该 v 替换为被动或 Gaussian，也不能从局部式推断有限 gap 的第三导数上端。

## 3　受保护真正静态项与残量负结果

用原比较 Gaussian q_i=K_i+2.974, mean .824 e0；仅数学分解 B_i=−q_i X_i+D_i，D exact 原非线性。对本 quartet 不会出现 ∂_{−j}(−q_i X_i)。上式中双纯线性 B 部分是 Σ_i c_i J_i，c_i=2Σ_{j<k, j,k≠i}q_j q_k，J_i=Re μ[v_i∏others]。这些数字 exact rational:
   c_a=4904.644056, c_c=1884.388056, c_−b=3663.580056.
实际 stationary J_a+J_c+2J_−b=0，因此真线性贡献严格为
   (c_a−c_−b)J_a+(c_c−c_−b)J_c.
取 recovery_archives/phase_shared/fn_history_phase_graph/SHARED_PRICE.json 原严格 Ja [-5.26790262,1.72737267] μunits 的稍宽 directed [-5.267903,1.727373]，以及原 base/density_phase_current/REPORT.md Jc [3.10216630,10.55972094] μunits， exact
   **linear part ∈[−.0253255757875,−.00337556901875]**.
是真实有号的一个分量，不是完整三阶导数。

剩余项包括 X_l D_j X_k、X_l D_jD_k、X_l ∂D_j。source.py 用真实密度 radius σ=.4251917227372341、已有 D4 保护、圆复 Gamma moments、真 stationary v=Π_sol(gβ) 拿 full current bound。Gaussian Hodge trial 在精度 q_i 的中心变量下给 admissible gradient subtraction（移 .824 只产生梯度），solenoidal Gaussian Wγ rank2，故 true current squared≤g²(1+σ√14)||Wγ||²γ; ordinary beta-centered gradient trial 同时有效。真实全 current norm upper1.653182；按 full cubic orbit 各行 divide √n，不当作可见 conditional energy。两 D 项以确定的有限截断 L∈{.5,.75,…,4} 同时合法，L||D_j||4||D_k||4 + ||X_l1_|X_l|>L||4 ||D_j||8 ||D_k||8，尾按整数不完全 Gamma 和 exact e^-x upper；一 D 项用 exact Gaussian X_lX_j L4 及真实密度方差。全部分数和向上整根。残余上端巨大，**local S''' abs≤73.107958**。旧独立 abs 的 generic D8 更松，不作为通过。若能证明 uniform sup_{0≤t≤h}|S'''(t)|<6 W_c,L/h³=3.439761878276025，Taylor S(0)=S'(0)=S''(0)=0 则可严格给 W_a+2W_−b negative at h。当前 73.11 是局部证书上端，不是实际值或真实导数 lower；远不付，更没有 uniform time proof。进一步应定价 true signed residual current 或保护第二个有限 gap aggregate，不增加高阶重复扫。

## 4　D3 门控精确障碍：新的边界流，不是三重增量

硬 D3 中帧 gate G(X 或原 noisy readout)，通过真实站稳关系把中心差转成两帧：W_i^G=Re E[G0 g_i(x)y_i−G_t g_i(y)x_i]。必须在第二项用 G_t，不能错用 G0。定义 barG=(G0+G_t)/2,δG=G_t−G0, P_M=∏M_i, Q2=Σ_{i<j}Δ_iΔ_j M_kM_l,Q4=∏Δ_i。逐项精确恒等式并用 E[G_tP_t−G0P0]=0：
    **Σ_i W_i^G = Re E[barG C3+δG(−2 P_M+Q2/2+3Q4/8)].**
algebra.py 独立完全符号核验。G0=G_t=1 恢复 §1。对于光滑 latent gate，h→0 有
    (Σ W_i^G)'(0)=2 E[G v·∇P]=−2 E[P v·∇G].
不是 h³：边界 current 是真实 signed 通量，不能当裸 mass 或梯度项删掉。硬 gate 可按平滑逼近/表面通量定义（需要实际通量 integrability），未声明 derivative 对硬门自动有界。对于原 noisy readouts，两个 exposures 独立 Gaussian 噪声即使 h→0 也有随机 Δ，故更不能套用 latent 小时间 pathwise Δ 尺度；但上述有限 gap exact algebra 仍成立（联合观测平稳），所有符号无需新 detector。真实 D3 sum 必须独立保护 gate-flux terms，不会通过 B 那种无门 triple increment 价自动支付。

因此本次是固定真实驱动下新的有号局部 cancellation 与 D3 边界源定位。未改动 T_D3/S_D3 区间，未增加原 Q projected share，未区分完整物理 J² vs Jp 或推到临界族。No actual new experiments, no confirmation, no Gate D PASS.

Exact replay: python algebra.py and python source.py; ledger file records source hashes. Original condition premises inherited, not new confidence claims.
