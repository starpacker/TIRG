# 真实 conditional mixed kernel 的第一相互作用导数：cutoff 面积项不会普适相消

仅数学，Gaussian 被动基点 r>0、真实 quartic u 插值，原固定有限 Fourier 球 B_R、原 distinct i=b,j=c。高壳 T={αR≤|p|≤R}, 0<α<1 固定；R sufficiently large (排除 0、±i、±j、±i±j)。C_{T,a}=½Σ_{p+q=a,至少一高} X_p X_q，D_T=C_T·∇low。记 K(u)=μ_u[B_u(f_j Ū_i−f_i Ū_j)]，B_u=−½ div_{μ_u} V_J，U_i=D_T S_i，S_i=|X_i|²，f_i=S_i−μ_u S_i，Ū conditional centered。V_J=−2P(φ Kφ)；K_p=9|p|²，q_p=K_p+r，Gaussian s_p=1/q_p。原实正交 Fourier convention Σ_{a=±i} X_a ∂_a S_i=2S_i。以下严格是 u=0 的导数及 R→∞，不是 u=1 或临界 fixed-drive 结论，不交换 u,R 极限。

## 1. 移除全部 Gaussian tadpole mass tangent

W=∫φ⁴/24。Gaussian Wick decomposition W=W4+(σ²/4)∫ :φ²:+const，σ²=Σ s_p，W4=∫ :φ⁴:/24。K(0)=0 对任何 positive Gaussian mass；因此对 W2（纯质量 tangent）的完整一阶响应严格零，包括 B′、centering、conditional centering 和 measure derivative。问题只剩 W4 的 derivative。

上一报告 exact derivative：

    K′(0)=½ Γ[(V_J·∇W4) A]−Γ[B_0 A W4]+Γ[B_0 A′],
    A=f_j U_i−f_i U_j,
    A′=f_j Cov(U_i,W4|low)−f_i Cov(U_j,W4|low).

raw center derivative 因 rank2 对 rank4 为零，ΓW4=0。Γ[U_i|low]=0，故最后一项可用 Γ[(P_c B_0) A W4] 精确写成；P_c B_0 保留纯低 Wick legs。这使 conditional correction 的图上作用非常明确：

    K′(0)=½ Γ[(V_J·∇W4) A]−Γ[(Q_c B_0) A W4].

即所有 pure-low B_0 图确实相消，但只删 B 全低，不删 B 的两个大动量 leg 至少一个在 T 的图。该恒等式不借助 median 或数据。

## 2. 唯一有面积规模的 Wick topology

U_i 每项 rank3，含低 derivative ±i、pair p,q 总 a=±i 至少一高，故 |p|,|q|≥αR−|i|，均为大动量。f_j U_i 是 rank5。B_0 在 Γ 下 rank1/3；其 rank1 只有 zero mode，而 A 的五腿无 zero，因此该 rank1 对 W4 不贡献（rank1 只能与 A 配一腿）。对 rank3 B 与 rank4 W4，所有 Wick contractions 的 legs count 强制 A–B=2，A–W4=3，B–W4=1。于是 B receives A 的两条腿，shared B–W4 momentum 是两腿和的负值；无额外 momentum loop。B rank3 系数来自

    −<q X, M KX>=−Σ_{p+q+l=0} q_p K_l X_p X_q X_l

（B divergence 至多 rank1）。Q_c B 删除所有 B 腿全低的词。保留两个大 A 腿 p,q 同时接 B 的 topology：第三 B 腿 charge a 为固定低，W4 四腿均固定 visible；B 的两大腿至少一高所以不被 Q_c 删除。这是唯一不含 extra high propagator 而 B coefficient 能达 O(R⁴) 的 topology。

其余情形有严格 O(R) 或更小总界（常数依赖 α,r,i,j）：

* ½(V_J·∇W4) 对 rank5 A 只用 rank5 coefficient，至多 5!×常数×R²；两大 A propagator 各 O(R^-2)，O(R³) 个 pair，故 O(R)。
* B 接一个大 A 腿时 shared B–W4 momentum 也是大，额外 O(R^-2) propagator，B≤O(R⁴)，两个大 A propagator O(R^-4)，总 O(R)。
* B 接零大 A 腿时 B coefficient 与 shared low propagator 均 O(1)，总 O(R^-1)。

所有项的排列组合数固定，mask 只减少 count，界不依赖 R。即使某一大腿落 T 外，该分析仍成立，因为绝对大小≥αR−|a|。这支付了除主 topology 外的一切图，**包括 conditional-centering derivative**，不是仅猜测图的阶。

## 3. 主 topology 系数及外面积不消

对固定 a≠0，定义 pair mask N_pair(a)=#{p+q=a,p,q∈B_R, p 或 q∈T}，ordered count。大腿配对给正系数

    d_a=½ Σ_mask s_p s_q [q_p K_q+q_q K_p+q_a(K_p+K_q)+K_a(q_p+q_q)].

B 的 6 个有序 permutations 已全包括；C 的 ½ 在前，p,q ordered。大 pair p=q 不可能。每 summand =1+O(R^-2)，故 d_a=N_pair(a)+O(R)，d_{-a}=d_a。B 与 U_i 的大腿 contraction 留 −d_a X_a z_{−a}，加 ±i 为 −2 d_i S_i。由于 W4 在该图恰接 f_j 的两腿、z_i 与 B 的第三腿，

    −Γ[(Q_c B_0) A W4]_main = 2(d_i−d_j) Γ[f_i f_j W4].

用 distinct i,j 四个 charge ±i,±j，24 permutations 与 W4 的 1/24 抵消，Γ[f_i f_j W4]=s_i² s_j²>0。

N_pair(a)=2 n_out(a)−n_T(a)。根已证明 n_out=N_T−π|a|R²+O(R)。类似 inward boundary 对 inner ball B_{αR} 的 loss count 给 n_T=N_T−π(1+α²)|a|R²+O(R)：两层 boundary 相离，外壳平移离开外球的串数损失为 π|a| R²；向内移入 excluded inner ball 的损失等于 inner ball 平移后离开 inner ball，π|a| α²R²，外球条件对大 R 自动满足。整数边界 inclusion radius 采用原 shell exact < vs ≤，O(R) 误差由沿 primitive a 的 lattice line 计数同证。于是

    N_pair(a)=N_T−π(1−α²)|a|R²+O(R).

最终严格渐近（把前述固定 topology 与所有 O(R) 余量合并）：

    K′(0)=2π(1−α²)(|j|−|i|) s_i² s_j² R²+O(R).

对 b,c，|j|=√5>|i|=√2，leading positive nonzero。这里是完整 conditional mixed kernel 的一阶 interaction derivative；其 inner-boundary dependence 因 D_T 本身依赖所选 shell mask，不能拿它当全部物理 F_h。迹体积消去后，外 cutoff 的 R² 贡献 **没有被完整 weighted divergence/r/u/conditional-centering Ward 普适消掉**；该特定高核的 derivative 仍有面积主部，即便所有这些项皆真实保留。等价于独立真实 cross-power interaction covariance derivative −s_i² s_j² 乘 trace geometry；其余拓扑至多 O(R)。

这只在 positive mass Gaussian anchor 的 u=0 derivative；u 固定1 可能存在 further signed cancellation，full fixed-h T2、boundaries、T_r 也可能消去本项。不能推出 physical p_R 或 J² dominance，不能把 derivative R² 直接当固定 u 的 R²（非一致 Taylor）。但已给出严格反证：没有仅由 full stationary weighted-divergence/mobility Ward 强制该 conditional kernel 在全部 interaction directions 上删掉真实 cutoff 面积项的恒等式。要证明最后物理 F_h 的临界抑制，必须给具体其它传播/score arms 的有号抵消或非微扰相对估计。无新积分/采样，Gate D 未通过。
