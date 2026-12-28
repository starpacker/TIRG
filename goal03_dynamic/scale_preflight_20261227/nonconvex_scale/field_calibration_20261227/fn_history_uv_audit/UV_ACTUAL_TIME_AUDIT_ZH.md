# Gaussian UV 均匀化独立审计及真实 generator 时间尺度的严格接口

范围：不新增真实物理轨迹/确认/Phase04，不改变 frozen protocol。对 root 的 UV_FORCE_HOMOGENIZATION_AND_RG_COUNTERTERMS_ZH.md 独立代数与数学审计；以下真实模型结论仅依赖实际有限 Fourier generator，不把 Gaussian 证明移作真实 fixed-drive 极限。

## 1. Gaussian 部分审计

a_p=m+9|p|²，c(p,q)=-9p·q，q=k-p，g_R²=3/(2500R)。二阶 Wick covariance 的 ordered pair factor 2 正确。a_p+a_q~18|p|²且 c²/(a_pa_q)→1，球内 lattice Σ|p|^-2∼4πR。边界厚度 |k| 的体积 O(R²)，每项 O(R^-2)，故正确 H^-1 limit 2×3/2500×4π/18=π/1875，martingale bracket intensity=2π/1875。对非零 k 复 modulus 与 √2 Re, √2 Im 正交实坐标规范同值；zero k 为实标量。各不同实 Fourier 方向的 Dirichlet pairing 由 charge/反射严格正交。Hessian 稀疏每行常数项和最大 O(g_R)，Schatten Hölder 给 Var bracket O(g_R⁴ tr Σ²)=O(R^-2)，Σ² 迹在 3D 有界。连续 martingale CLT 的 bracket convergence ucp 可直接由 E sup_{t≤T}|∫^t(Q−EQ)| ≤ T||Q−EQ||_2 给出，而对 fixed original Brownian cross-bracket 同理。h_k correction finite-dim L² O(R^-1) 与 increments ≤ C min(R^-1,|t-s|)；Gaussian fixed-degree hypercontractivity 给 q>2 and Kolmogorov tightness，所以 correction 在 C[0,T]→0，确可得积分力过程 limit 而不仅是 covariance。joint independence 仅指明确列入 martingale vector 的 fixed original Brownian；若还需同 low initial state 独立，需稳定 CLT 或显式 conditioning argument。不要宣称真实非线性过程独立。

线性 self contraction：h 对 X_q derivative=2g c(k−q,q)/(a_q+a_{k−q}) X_{k−q}。与 β_q 的两种跨 contraction 给 4g² c(k−q,q)9(k−q)·k/[(a_q+a_{k−q})a_{k−q}]，变换 q↔k−q 即原报告式。β_q 内部 self contraction 为中心化 zero q 且 h 对 zero 的 derivative 为零。c ratio identity =1/2−(9|k|²+2m)/[2(a_q+a_{k−q})] 正确。对称 q 和 k−q 在同一截断域，高 q average ≈[|k|²/|q|²−2(q·k)²/|q|⁴]/2。角均值1/3给2π|k|²R/3；乘 4g²×1/2 yields π|k|²/625 正确。该反扩散符号只属于这一项，不能称总有效动力学不稳定。

normal cubic sym coefficient B_R=2g²/3 Σcyclic ratio×c。内区 ratio→1/2，Σ c(r,s)=9(Σ|q|²−|k|²)/2，因此 B_R~g² Σ K/6。Wick factor6 和 rate sum denominator 给 scaled constant (3/2500)²/486×I_total。对 |q|<δR singular block 的估计可用 a_s≈a_r when r>2δR and k fixed；q count~(δR)³、sum a_r^-2 ≲1/(δR) gives O(δ²R²) before g⁴. 含 q 分母项 O(δR²)。故奇点可移除后作普通 Riemann sum。I_total=3×8π²(π²/12+3/4)；独立 deterministic angular integration outer remainder π²/12−1/4 exact consistency。极限 1.1036179593707e−6 正确，norm relative to initial sqrt π/1875 ≈.025665。Conclusion: Gaussian H^-1 非零阶说明一步 corrector 不闭合，但实际余项可与其它作用抵消；既不证明 actual nonlinear time renormalization 非零，也不证明 actual KL 下界。无错误发现，范围/归一化要保留。

## 2. 真实 finite-R 活动 generator：严格 radial Lyapunov（非梯度近似）

真实 drift b(X)=ΔX−rX−(u/6)P_R X³+g P_R|∇X|²+H e0，X 在 Fourier 球 W_R，L=Δ_coordinate+b·∇_coordinate，均匀 Haar spatial norms。工程 Kmax=9R²,u=R/3,g²=3/(2500R)，所以 g²Kmax/u=81/2500。利用正交 P_R 与周期积分分部，
 ⟨X,β(X)⟩=g∫ X|∇X|²=−(g/2)∫ X² ΔX,
 |⟨X,β(X)⟩|≤(g√Kmax/2)||X²||₂ ||∇X||₂
 ≤(1/4)||∇X||²+(g²Kmax/4)||X²||².
从而真实全 drift 严格满足
 ⟨X,b(X)⟩≤−(3/4)||∇X||²−u(1/6−81/10000)||X²||²−r||X||²+H X0.
quartic fee=0.1585666667u，正且保持 uniform relative coercivity。又 ||X²||²≥||X||⁴（unit Haar measure），因此每个有限 R 上 r<0、任意有限 H 也可由 quartic 吸收，L||X||²=2N+2⟨X,b⟩≤C_R−c_R||X||⁴。标准 stopped Lyapunov argument 排除爆炸；紧集返回及有限维 uniformly elliptic full additive noise 提供 invariant existence 和 uniqueness (irreducibility,strong Feller)。更高 (1+||X||²)^d 的相同 Lyapunov 给 polynomial moments；L exp(δ||X||²) 的 quartic negative term dominates，亦能获得 finite-R exponential moments with dimension-dependent constants。这保证真有限 R stationary process 是明确数学对象，不需要 Gaussian 代理。

但 synchronous coupling 的 Jacobian 不是上式：任意 tangent z∈W_R,
 ⟨z,Db(X) z⟩=−||∇z||²−r||z||²−(u/2)||X z||²−g ∫ (ΔX) z².
最后项不定号，无法由径向 Young 直接换成 uniform contraction。特别 r<0 时 X=0,z=zero Fourier 边的 Jacobian 正，故 global strong monotonicity 无条件失败。径向 bound 的噪声 injection N=Θ(R³) 随 R 增大，不能从 finite-R recurrence 得到 low-mode τ uniform 或 critical z。

## 3. 真实 stationary generator 的精确时间尺度 operator comparison

实际 invariant density ρ_R 光滑正；S_R=−ρ_R^-1 div(ρ_R∇) 为对称 Dirichlet operator，J_R=b−∇logρ_R，div(ρ_R J_R)=0，T_R=−J_R·∇ skew，A_R=−L=S_R+T_R。对 centered real f∈L²(ρ_R)，若相应 resolvent/inverse domains 成立（例如先在 bounded form, finite Galerkin 后以闭 form 取极限；遇零/无 gap 可用 λ>0 resolvent）：
 sym A_R^-1=(S_R+T_R* S_R^-1 T_R)^-1.
证明令 B=S^-1/2 T S^-1/2 skew，sym (I+B)^-1=(I−B²)^-1；乘 S^-1/2 即得。对应变分式
 Q_R(f)=⟨f,A_R^-1 f⟩= sup_g [2⟨f,g⟩−||∇g||²−||S_R^-1/2 T_R g||²].
定义 signed integrated stationary correlation time τ_int=Q_R(f)/Var_ρ f（需积分存在）；它是一种可操作真动态定义，若振荡模式需另外证明与 RG 动态尺度匹配，不能无条件同 e-fold time 等同。固定 real unit low Fourier 坐标 f=X_k−E X_k，||∇f||²=1，trial g=t f exact optimization，
 τ_int≥Var_ρ f / [1+||S_R^-1/2 T_R f||²].
若 ρ_R 真 Poincaré spectral gap λ_R>0，反对称 semigroup L² contraction 给 τ_int≤1/λ_R（或直接 variational neglect T）。这给实际 frozen protocol 的数学认证路线：若在真实固定物理驱动下 uniform Var f≥v*>0、uniform low-current H^-1 price ≤M、uniform gap λ_R≥λ*>0，则 engineering τ_int∈[v*/(1+M²),1/λ*]。物理 τ_int=κ² engineering τ_int，足以排除 engineering gap趋0或∞（在该 τ 定义下）。要真实 macro fixed limit，仍需 scalar τ amplitude convergence/unique limit 和相机响应均匀非零。反之若真实 z>2，该完整条件体系不可能同时成立。

注意实际 T_R f=−J_R·∇f，并非裸二次 β_k；S_R 也不是 Gaussian A_G。真实 density 未有 uniform comparison，不能拿 Gaussian H^-1=π/1875 当上述 M；被动 high-mode conditional gap 不等于全主动 ρ_R Poincaré。仅静态校准二阶方差不能证明任何一项：真实 f 的 stationary correlation derivative at 0 精确 −||∇f||²=−1，不依赖 active; 但二阶曲率在域内为 ||Sf||²−||Tf||²，skew 可很大。明确反例同 stationary N(0,I_2) 的 rotating OU dX=−(I+ω E)X dt+√2dW, ω任意, E 反对称旋转。对 f=X1，静态方差=1及初斜率−1完全一致，而 τ_int=∫e^{−t}cos(ωt)dt=1/(1+ω²)→0，首个 e−1 crossing 也趋0。说明即使同 true static law 和 symmetric gap，也需真实 current/propagation；有限静态校准不能独立证明真实动态 time normalization。若另有 slow modes 或 nonoscillatory relaxation，τ_int 的解释也需核对，不能将其代替指定 camera-defined dynamic response without justification。

## 4. 实际 corrected-coordinate 方案及障碍

固定 low mode f=X_k，Gaussian h=A_G^-1 β_k。真实 L=L_G+δb·∇， δb 非小；exact
 L(f+h)=−a_k f+(δb_k−β_k)+∇h·δb.
这恰消去裸高瞬时方差二次 β_k，但保留线性和 cubic self feedback。若能从真实 invariant ρ_R 证明 ||h||_{L²(ρ_R)}→0、||L(f+h)||_{L²(ρ_R)}≤C、||∇(f+h)||_{L²(ρ_R)}²≤C，则 stationary martingale formula 给
 E_ρ |(f+h)(X_t)−(f+h)(X_0)|²≤2t² C²+4t C,
从 f 的 stationary variance lower 得统一连续性/非零 first decorrelation time lower（若实际残余仅 H^-1，需 forward-backward stationary Itô trick/再 corrector）。但 Gaussian 正规 cubic H^-1 非零且瞬时方差可能不断增长；单步 corrector 不给所需强 L² bound。真实 gap/time upper、finite-drive current H^-1 仍完全开放。

可采用 exact comparison S_R 由真实 ρ_R 与某 Gibbs/renormalized reference 的双向等价控制（若有足够 uniform pointwise ratio 或特设 form inequality），然后单独通过 signed current Hodge flux 构造 T_R f 的 a priori H^-1 bound：若 T_R f=δ_ρ Z with ||Z||_{L²(ρ_R)}≤C，则 ||S_R^-1/2 T_R f||≤C。纯 Gaussian bracket/self terms 提供该构造的候选但不提供真实 moment. 更一般，可先对 λ>0 使用相同 resolvent identity，并以 uniform bound 取 λ→0；不能假定非平凡 invariant density 按 Gaussian reference 可比较。

结论：真正新增且不依靠 Gaussian 的结果是 actual fixed-drive finite-R global radial Lyapunov/稳态存在，以及精确真实 generator 对称能量+current H^-1 的两边时间尺度准则。没有获得实际 uniform macro-time certificate，不证明 z、θ 或 Jp 主导；这一失败需要明确保留。数学证明不改变原 protocol。
