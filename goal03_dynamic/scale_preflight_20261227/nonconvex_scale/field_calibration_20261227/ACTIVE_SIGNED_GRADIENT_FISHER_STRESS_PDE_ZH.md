# signed-gradient 的真实 gap PDE：相机 current pairing 只由 Fisher stress 与读出注入驱动

接续 2968f41 的全电影 Doob 方差预算和小相机注入。本次给出**gap 内精确非线性传播方程**，不是将 signed-gradient 的小跳跃直接推断为小解。它把真正时间预测面积的演化归结到左右条件 Fisher stress 与真实 current strain，来源和代价均可逐项审计。

## 1. 实际两侧 Markov likelihood 的一形式方程

固定真实 stationary ρ，L_±=−H±A，A=v·∇，H=−D div_ρ∇。设一个 gap 中 l(x,t)=q_L(l_record|x,t)，r(x,t)=q_R(r_record|x,t)，实际
  ∂_t l=−Hl−Al,  ∂_t r=Hr−Ar.
记标量 f=lr，一形式 α=l dr−r dl。这里 d 是对状态变量 x 的 exterior derivative；时间导数用 ∂_t。真实 current 的 Lie 导数满足 Leibniz 且与 d 交换。直接微分：
  (∂_t+ℒ_v)α
   = d(lHr+rHl)−2[(Hl)dr+(Hr)dl].
定义对称 stress 张量 T(l,r)=dl⊗dr+dr⊗dl。其 weighted divergence
  (div_ρ T)_j=(Δl+score·∇l)∂_j r+(Δr+score·∇r)∂_j l+∂_j(∇l·∇r),
故 Hl dr+Hr dl=−D div_ρ T+D d(∇l·∇r)。使用 H(lr)=lHr+rHl−2D∇l·∇r，精确化简：
  **(∂_t+ℒ_v) α = dH(lr)+2D div_ρ T(l,r).**
这个式子适用于实际非线性生成元，未作 Gaussian 或小 g 近似。

对任意固定整部 movie 测试 W(l_record,r_record) 联合积分，令 f_t=E[W|X_t]、S_t=G_R−G_L，实际 score stress
  ℳ_t=E[W(s_L⊗s_R+s_R⊗s_L)|X_t].
得到真实 gap PDE：
  **(∂_t+ℒ_v) S_t = dH f_t+2D div_ρ ℳ_t,**
  ∂_t f_t + A f_t=D δ_ρ S_t.
配合前次已证相机帧间 jump
  S(t_j^+)−S(t_j^−)=−2 C_wh^* E[W G_j|X_tj].
因此现在明确了 gap 内外全部 source；不是仅给逐帧 Fisher 总量。对数学插值 L_a，用 a v 代 ℒ_v，实际 d/dt 公式和 C 确定即可。

## 2. 真实 current pairing 的时间增量：Lie 项及梯度项完全取消

定义 j(t)=Eρ[v·S_t]。因 weighted-divergence-free v，Cartan identity
  ℒ_v S=i_v dS+d(i_v S)
给 E v·ℒ_v S=0（第一项 skew 与 v 重复合同，第二项为梯度）。E v·dH f=0。同一真实 ρ,v 下，
  **j'(t)=2D Eρ[v·div_ρ ℳ_t]=−2D Eρ[Dv:ℳ_t].**
ℳ 对称，故只需**真实 sym Dv strain**，而不是整个条件直接 curl。若用插值 v_a=a v，则上述 identity 对固定 v pairing 仍成立（i_{av} 的相同取消）。实际 movie 的方向差导数已知 ∂_a E_a W=.5∫ j_a(t)dt。

各帧 jump
  Δj_j=−2 E[W G_j· Cwh v(X_tj)].
整部 movie 外无另一侧记录时 S 为 ±梯度，因此 j(0^-)=j(T^+)=0。于是任意有界时间权在这条时间路径上做精确分部。例如 nonzero real frequency ω，
  iω ∫_0^T e^(−iωt) j(t)dt
    = −2D ∫_0^T e^(−iωt) E[Dv:ℳ_t]dt
      +Σ_j e^(−iωt_j) Δj_j
（包括端点 jump，无额外 boundary）。在 ω→0 不得直接除零；∫j dt 可用 t-centered 分部但会带实际时长代价。这里是**时间 Fourier 权**，非标量 Dirichlet H eigenvalue，不能互换。

## 3. 用前次真实 Doob 隐藏损耗进一步缩小 stress 形式

任取 W 有界（L² 通过可积性近似）。实际 forward predictor gradient a_R(L,x)=∇_x E[W(L,R)|X_t=x,L]，以及 G_R=E[a_R|x]。由条件独立，
  ℳ_t=E[s_L⊗a_R+a_R⊗s_L|x]
      =E[s_L⊗(a_R−G_R)+(a_R−G_R)⊗s_L|x],
因为 E[s_L|x]=0。令 C_R(x)=Cov(a_R|x)，I_L=E[s_L s_L^T|x]，B=sym Dv，
  |E[B:ℳ_t |x]| ≤2 || I_L^1/2 B C_R^1/2 ||_*
                 ≤2 sqrt(tr(B^T I_L B) tr C_R).
亦可用 reverse C_L,I_R 的对应式。这里真正保留了 **左右 score 与传播梯度的条件 covariance**，没有只乘后验均值。

对全时段，
  D∫ |E[B:ℳ]| dt
  ≤2 sqrt(D∫ E tr(B^T I_L B)dt · D∫ E tr C_R dt).
前次真实 Doob isometry 给 D∫E tr C_R= D∫V_R≤.5 Var W，并精确记录在 hidden direction loss 项；而第一因子是**真实 strain 加权的左条件 Fisher**，不是普通 Fisher trace。现有真实 Hodge strain 已有全空间 D E||Dv||²=O(g²(1+g² log² b))；单线性 camera [H,A] block b^-2。仍须控制 I_L 与随机 strain B 的联合方向，不能把平均矩之积偷换为平均乘积。

jump 同样留有 camera-specific factor：
  Σ_j |Δj_j|²
  ≤4 E||Cwh v||² Σ_j E|J^+_j|²
  ≤4 E||Cwh v||² Var W.
因此 DΣ|Δj|²≤4D||Cwh||² E||v||² Var W=O(b^-2 Var W) 在固定物理 drive 且匹配低 camera SNR 下。此为 D 加权 jump 代价，不可忘记 D 在实际频率规范化中的位置。

## 4. 实际可操作的剩余目标

与协作方的 neutral hidden covariance/12x12 左右预测结构相比，这里把 full movie 的真正方向差的**时间变化**精确归结为：
1. camera readout 在低方向的 explicit jumps；
2. actual sym Dv 与左右 hidden prediction covariance 的 stress 合同。
没有再用物理空间电荷代替时间频谱，也没有假设 gap 内 small input 自动得到 small output。接下来的关键是利用真实 camera 约束证明
  D∫ E tr(B^T I_L B) dt （或 reverse）在有利方向衰减，
并把 ω/λ 权及低频余项同时支付。若只有总 I_L trace 或总 current strain 分别有界，则不足以控制其联合方向。该恒等式还需与协作方真正 signed spectrum 的 source 逐项匹配，当前不宣布 θ>0 或 Gate D。没有增加物理轨迹。
