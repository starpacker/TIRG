# 真被动 Gibbs：混合条件核的高动量动力学迹，体积项在 b,c 有号组合中抵消

数学-only。原有限 Fourier Galerkin、真实被动 quartic Gibbs μ；原 active 固定 h=.004 的 J² 混合核需要包含本文项，但本文不是全部 fixed-drive 或 Gate D。T 是高 Fourier 壳层，反演对称、不含零模及 b,c。L 为其补空间（低条件坐标），P_T,P_L 正交投影。

令 G=KX+rX+(u/6)C (C=Pφ³)，M=DM_Cfield=P(φ·) 为真实乘法矩阵，C_{T,a}=½Σ_{p+q=a,至少一高}X_pX_q。高梯度是 ∇_T C_{T,a}=P_T M e_a，J 物理顶点 V_J=2P(φΔφ)=−2 M KX。真实 mixed commutator 的条件核

    k_a=½ Eμ[V_T·∇_T C_{T,a}|L]−½ Eμ[Cbar_{T,a} div_{μ,L} V_L|L].

这里 Cbar=C−E[C|L]。将第一项 KX=G−rX−uC/6 展开，高 G_T 项在真实条件 Gibbs 分部积分后严格等于

    − E[div_T(P_T M P_T M e_a)|L] = − n_T(a) X_a,

n_T(a)=#{p,q∈T:p+q=a}。证明：对任意实正交 sin/cos 基，div_T(P_T M P_T)=P_T Σ_{p∈T}e_p²=0，因为对称 Fourier 子空间的对角谱核为常数且 0∉T。余下链式项是 Σ_{p,q∈T} ⟨e_p,φ e_q⟩⟨e_p e_q,e_a⟩。高投影核 Π_T(x,y) 的平方 Π_T² 傅里叶乘子恰 n_T(a)，故 trace= n_T(a)X_a；无 Gaussian 假定。该式对实 cosine/sine 两个方向同成立。

完整条件 k_a 的剩余项必须保留：

    k_a=−n_T(a)X_a
       − E[(P_T M P_L G_L)·P_T M e_a|L]
       + r E[(P_T M X)·P_T M e_a|L]
       + (u/6) E[(P_T M C)·P_T M e_a|L]
       − ½ E[Cbar_{T,a} div_{μ,L} V_L|L].

不能把第一项当成独立的 observable p；后续低散度、势能、条件中心化可能再抵消。

## 有号 b,c 功率迹的精确缩阶

取未归一化 f_i=S_i−P_i，S_i=|X_i|²，真实中心 P_i=Eμ S_i。对 b,c 有号 pairing E[k·(f_c∇f_b−f_b∇f_c)]，仅 trace 部分严格为

    2 [n_T(c)−n_T(b)] Covμ(S_b,S_c).

因为 X_i·∇_i S_i=2 S_i，中心化恰消去 disconnected mean。若归一化功率，整体除 P_bP_c。并非两个 trace 绝对值相加。T 位于球形外壳 {αR≤|p|≤R}，对固定 a，N_T−n_T(a) 为平移 a 时离开壳的 lattice points，仅在内外壳边界的固定厚度邻域，O_a(R²)，故差 n_c−n_b=O(R²) 而非 O(R³)。这是**实际真 Gibbs 有号高迹的体积项抵消**，不依赖主动/被动动态高低独立。

还有一条 exact physical Ward（真被动 Gibbs）：因为 ∇S_b·∇S_c=0，E[f_c L S_b]=0，而 L S_b=2−2κ_b S_b−(u/3)Re(Xbar_b C_b)，κ_b=K_b+r。于是

    2κ_b Covμ(S_b,S_c) = −(u/3) Covμ(Re(Xbar_b C_b), S_c),

c 同理。这说明剩余壳面迹也必须由真实相互作用的跨模 covariance 产生，不是裸 Gaussian kinetic volume。该式对于 κ_b>0 可直接除；临界非凸族不能默认均匀低 κ。并不证明 covariance 有附加所需幂。

## 精确格点审计

脚本 trace_counts.py 仅计数，无物理积分。全部阈值与 R3–R24 数值在 TRACE_COUNTS.json。原 R3 最高三个阈值的 trace 数据：

| K*=9×整数 | N_T | n_b | n_c | n_c−n_b |
|---:|---:|---:|---:|---:|
|54|66|16|10|−6|
|72|42|4|6|+2|
|81|30|4|0|−4|

方向差甚至改变符号，不能单独宣称其固定符号。比例 |k|²≥(2/3)R² 的壳从 R=8 到24：N_T 920→26338，n_c−n_b −158→−2476，显示绝对体积项确实不应被当作 signed price（证明为上述边界计数，不依赖此有限数据拟合）。真实 R3 passive r=u=1 的 BL 仅可给 |Cov(S_b,S_c)|≤2/(19×46)，因此 trace 绝对价尚不小；本文保留其精确有号结构。其它低 G、r/u terms、conditional divergence 以及 fixed h 传播/score endpoints 未付，不能证明 Jp 主导，更不宣称 Gate D PASS。
