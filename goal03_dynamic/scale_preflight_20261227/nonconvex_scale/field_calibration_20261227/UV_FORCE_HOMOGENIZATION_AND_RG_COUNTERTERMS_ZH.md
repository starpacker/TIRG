# 固定物理驱动的 UV 活动源：Gaussian 锚点严格均匀化与非消失自作用项
**范围：** 与真实 calibrated continuous M1 相同工程 Fourier 球、g_R²=3/(2500R)；本页的随机场是明确的平稳 Gaussian OU 数学锚点，不是实际 interacting active 轨迹。未采样物理状态，未改变相机/驱动/确认集。目的不是新增局部 PASS，而是确定原 fixed physical drive 的 RG 匹配必须付哪些价格。

## 1. 瞬时小 g_R 不等于低模活动力可忽略

复 Fourier 表示满足 X_-p=conj(X_p)，归一化 E X_p X_q=δ_(p,-q)/(a_p)，a_p=9|p|²+m，m>0 固定。真实同形的二次活动源（零模减去 Gaussian 均值）
  β_k = g_R Σ_{p+q=k, p,q∈W_R} c(p,q):X_p X_q:,
  c(p,q)=−9 p·q.
称 A_G=−L_G。逐 monomial diagonalization 给 exact
  h_k=A_G^-1 β_k = g_R Σ c(p,q)/(a_p+a_q) :X_p X_q:.
取任意固定 k（含0）：
  ||β_k||²=2g_R² Σ c²/(a_pa_q),
  ||A_G^-1/2 β_k||²=2g_R² Σ c²/[a_pa_q(a_p+a_q)],
  ||h_k||²=2g_R² Σ c²/[a_pa_q(a_p+a_q)²].
这些是复 modulus 或对应单个正交实模的同一 norm。相同物理 g_R→0 时，第一项 Θ(R²)，第二项 **不消失**，第三项 O(R^-1)。

确实，当 |p|→∞、q=k−p、固定 k，c²/(a_pa_q)→1，(a_p+a_q)/|p|²→18。对固定内球去除有界 p，利用 lattice Riemann sums Σ_{0<|p|≤R}|p|^-2=4πR+o(R)。外部失去的厚度 |k| 的球边界只有 O(R²) 个 p，每项 O(R^-2)，乘 g_R² 则 o(1)。因此
  lim_R ||A_G^-1/2 β_k||² = π/1875,
同时 ||h_k||²≤C_k g_R² Σ (1+|p|)^-4 = O(R^-1).
有限 R 的 exact rational shell sums 保留了所有 ordered pair 与 Wick factor2。没有把 instantaneous variance 当动态有效强度。

## 2. 严格有限维 Brownian 极限（不是只靠 covariance 拟合）
平稳 OU 的 Itô 给精确 martingale decomposition
  ∫_0^t β_k(X_s) ds = h_k(X_0)−h_k(X_t)+M_k(t),
  M_k=√2∫∇h_k·dW.
任意有限组固定实 Fourier 模 k，记 H_k=D² h_k 常矩阵。由 |c|/(a_p+a_q)≤1/2，每一 charge pairing 在 Fourier 基中每行最多常数个非零 term，故 ||H_k||op≤C g_R（实/虚转换不改变阶数）。在真实数学 OU Σ=diag(a^-1) 下，bracket density Q_kl=2 ∇h_k·∇h_l 为 quadratic。其平稳期望由 Gaussian Dirichlet form 给 2〈β_k,A_G^-1 β_l〉，独立实正交 Fourier 模下为 diagonal，限 2π/1875 δ_kl。其中心化方差由 Gaussian quadratic form 和 Schatten Hölder 给
  Var Q_kl ≤ C||H_k||op²||H_l||op² tr(Σ²)=O(R^-2),
因为三维 Σ a_p^-2 有界。Cauchy 使每个 finite time horizon 的 bracket integral 在 L² 一致趋于确定项。同任意有限组低 Fourier 原 Brownian W_l 的 cross bracket 为 √2∂_l h_k 的积分，其 L²=O(g_R²)→0。故多维连续 martingale CLT 给 M_k 在有限工程时间区间趋于独立新 Brownian，独立于固定原低模 Brownian（joint limit）。

边界 corrector 在任意时刻 L²→0，且由 Gaussian semigroup 谱
  E|h_k(t)−h_k(s)|² ≤2 min(||h_k||², |t−s| ||A_G^1/2 h_k||²).
该 increment 是 joint Gaussian 二阶 chaos，于任意固定 q>2 的 Lq norm ≤(q−1)L² norm。Kolmogorov tightness 加有限维收敛到0，得到 h_k(X_t) 在连续路径空间趋零。因而 **整个积分活动源** 在 C[0,T] 中趋于新 Brownian intensity 2π/1875，尽管 bare g_R→0。数学锚点中此 leading UV effect 是额外的时间对称噪声，不自动导致 time arrow。真实非线性系统需证明其归类仍成立。

## 3. 同一 corrector 的活动自作用并非 o(1)：线性 Wick 项
对实际过程应用同一个 h，而不是把过程替换成 OU。写真实 b=b_G+δb，则 exact
  ∫β_k ds = h_k(X0)−h_k(Xt)+M_k+∫∇h_k·δb ds.
尤其 δb 含同一 β，不能删掉最后一项。Gaussian normal ordering（仅是实际多项式的代数分解）给该活动自作用的 linear coefficient
  [∇h_k·β]_linear = C_R(k) X_k,
  C_R(k)=4g_R² Σ_{q,k−q∈W_R} c(k−q,q) 9q·k/[(a_q+a_(k−q))a_q].
内 contraction p+r=0 若留下零模式则 c=0，不另加。等式也适用于 centered β_0，因为 h_k 对 zero-gradient mode 的导数为零。保留正常立方 residual，不能认为已控制。设 Kk=9|k|²。准确地
  c(k−q,q)/(a_q+a_(k−q))=1/2−(Kk+2m)/[2(a_q+a_(k−q))].
第二项贡献为 O(g_R² log R)→0。第一项用域在 q↔k−q 下对称，避开 lattice shell 边界近似。对高 q，
 (q·k/|q|² + (k−q)·k/|k−q|²)/2
  = (|k|²/|q|²−2(q·k)²/|q|⁴)/2+O(|q|^-3).
含 m 的差亦 O(|q|^-3)。球对称 Riemann limit 给 Σ term=(2π/3)|k|²R+o(R)。所以
  **lim C_R(k)=(π/625)|k|².**
它是 exact normal-order splitting 的有限线性项（正号，即对此 drift 项单独为反扩散）；不是完整 effective diffusion 的符号，actual conservative quartic、nonlinear residual 和 feedback 仍需支付。有限 R 的 exact arithmetic 经双边 shell symmetry 复算。

## 4. 对真正 Gate D 的启示
* 不能把 g_R→0 当作 actual fixed-drive path perturbation 小参数；积累的 Gaussian UV noise 和 self-action 已明确非零。
* 这些时间对称 leading correction 需要独立静态/动态匹配；若全部被合法 absorb 到相同固定点的参数、噪声及时间归一化，才有资格讨论剩余 J 与 p 的独立 RG scaling。
* 真 interacting active model 的 bracket concentration、真实 invariant law、∇h·δb 的非线性和有号传播 residual 未证。尤其不能用上面的 Gaussian CLT 证明实际 θ_A−θ_B 或 Gate D。它给出了清晰的非微扰障碍和一个可检验的匹配接口，而非拟合 2mω。

复现：gaussian_uv_force_homogenization.py、gaussian_uv_force_self_correction.py（JSON 为 exact rational 计算后的显示值，R≤8 附完整 H^-1/linear coefficient fraction）。无物理采样。

## 5. 一步 corrector 仍不闭合：Gaussian 正规立方余项的严格非零极限

将 ∇h_k·β 的 normal cubic 写成三腿 q+r+s=k 上的对称 ordered coefficient
 B_R(q,r,s)=(2g_R²/3) Σ_cyclic 1_{k−q∈W_R} [c(k−q,q)/(a_(k−q)+a_q)] c(r,s).
于是 Gaussian exact
  ||A_G^-1/2 N_k||² = 6 Σ_{q+r+s=k} B_R²/[a_q a_r a_s(a_q+a_r+a_s)].
固定 k，内区 q,r,s=Θ(R)、cutoff 边界之外，三个 ratio→1/2，故 B_R~g_R²(Kq+Kr+Ks)/6。令 q/R=u,r/R=v,s/R→−u−v，D={|u|,|v|,|u+v|≤1}。Riemann 極限
 lim ||A_G^-1/2 N_k||² = (3/2500)²/486 ∫_D [|u|²+|v|²+|u+v|²]/[|u|²|v|²|u+v|²]du dv.
证明奇点 cutoff 可移除：|B_R|≤C g_R²(a_q+a_r+a_s)，平方加 inverse price 后受 Cg_R^4 Σ_cyclic 1/(a_q a_r) 控制。任一腿 |q|<δR 的含 q 分母项 ≤Cg_R^4 (1+δR)R；不含 q 的项把 |r|≤2δR 的小块用同一 product sum 定价，余下 |r|>2δR 则 |s|≥|r|/3（R足够大），Σ_r a_r^-2 ≤C/(δR)，乘 q count O((δR)^3)，总 ≤Cδ²，故 limsup 被 Cδ 控制。先移除奇点后，边界壳相对体积 O(R^-1)，再令 δ→0。这个证明不依赖在奇点作无依据的 uniform Riemann approximation。

由三腿对称性，积分等于 3I，I=∫_D 1/(|u|²|v|²)du dv。极角积分给
 I=8π²∫_0^1 dr ∫_0^1 ds [1+min(1,(1−r²−s²)/(2rs))]
  =8π²(π²/12+3/4).
例如 r+s≤1 的部分贡献1；剩余内层积分为 −(1−r²)log(1−r)/(2r)−1/2+5r/4，积分 π²/12−1/4。由此
 **lim ||A_G^-1/2 N_k||² = 0.0000011036179593707058 >0.**
其 H^-1 norm 约第一二次活动源的 2.566%。数值不大却不随 R 消失，不能使用任意小 o(1) 余项掩盖它。仍是 Gaussian normal-order/control，非真实 active current 的 lower bound，可能由其他 terms 抵消或进一步流入时间对称系数。其价值在于明确必须处理真正 UV renormalization 与全历史投影，而非仅凭 bare g_R 小进行截断。附独立 deterministic floating lattice check；解析极限以本页积分为准。
