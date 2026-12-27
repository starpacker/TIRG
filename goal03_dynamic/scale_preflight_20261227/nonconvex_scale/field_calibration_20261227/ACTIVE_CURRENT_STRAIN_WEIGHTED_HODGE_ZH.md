# 真实主动驻态的 current strain：物理 curl 控制的加权 Hodge 能量及统一 log 代价

此前真实 Hodge 2-form 与左右隐藏 Fisher 的配对需要真实 current 的微分控制。这里提供一个不假设真实驻态 log-concavity 的显式新估计：真实 v 的相位空间 Jacobian、物理空间梯度、局部场×当前加权矩均由物理 curl 和真实漂移控制，固定物理 UV 下仅付 log² 尺度代价。未得到完整 2-form inverse 的定向界。

## 1. 物理漂移 Jacobian 的任意状态上界

真实归一化体积的有限 Galerkin 模型
  b(φ)=−Kφ−rφ−u Pφ³/6+gP|∇_space φ|²+H e0.
对任意真实实方向 h（同一 UV 带限），
  ⟨h,Db h⟩=−||∇_space h||²−r||h||²−(u/2)||φ h||²
              +2g ∫ h ∇_space φ·∇_space h.
关键不能假设 |∇φ|≤C|φ|；φ 零点会阻止这种逐点界。适用已发表的 Erdélyi–Szabados 加权**乘积导数**不等式：
  ||P' Q||_{L_p(T)} ≤ c^(1+1/p)(N+M) log(min(N,M+1)+1) ||P Q||_{L_p(T)}
for real trigonometric P,Q of respective degrees N,M. 见 [Erdélyi & Szabados, On a generalization of the Bernstein–Markov inequality, Algebra i Analiz 14(4), 36–53 (2002)](https://www.mathnet.ru/eng/aa868)（文摘精确陈述；常数为绝对但此处未定数值）。这项加权不等式有真实对数成本，不能把它漏掉。

固定物理 UV Λ 时整数 cutoff R~b_len。对每个坐标的实一维切片应用 p=2 该式，然后对其余坐标积分、转换回物理导数，得
  ||h ∇_space φ||₂ ≤ C_d Λ log(R+2) ||φ h||₂.
所以用 Young（u/4 部分）得到
  ⟨h,Db h⟩
  ≤−||∇_space h||²−(u/4)||φh||²
      +(R_*+4g² C_d² Λ⁴ log²(R+2)/u)||h||²,
其中 R_*≥|r_phys|。令 M_b=R_*+4g² C_d² Λ⁴ log²(R+2)/u。这是**所有状态、任意物理 Fourier 方向**的显式一侧界，不假设 Gaussian。真实共轭场 H 不进入 Db；物理 u,g,Λ 固定。不将它当作全尺度收缩，因为 −K 与正代价并不保证负定，log² 不能因 g 小而删除。原 R3 零场的独立有理 contraction certificate 不迁移为本式的跨尺度结论。

## 2. 真实 weighted Weitzenbock 恒等式：消去未知 ρ Hessian

v=b−D∇logρ，U=−logρ，div(ρv)=0。以实际 rho 的加权 de Rham 内积，1-form Bochner/Weitzenbock 给
  Eρ||Dv||_F² + Eρ[v^T Hess(U)v]
   = Eρ||dv||_(Λ²)² + Eρ||δ_ρ v||²
   = .5 Eρ||Dv−Dv^T||_F².
其中 Dv 指**相位空间 Jacobian**，D 是物理扩散系数。由于 D Hess U=Dv−Db，并且真实 stationary current 的加权不可压缩性
  E[v^T Dv v]=.5 E[v·∇_coords ||v||²]=0,
得到精确
  D E||Dv||_F² − E[v^T Db v] = (D/2) E||Dv−Dv^T||_F².

不能预先假定 Hess logρ 有界或 Dv 矩有限。对于有限维光滑非退化驻态，该式可用紧支撑径向 χ_R v 建立：δρv=0 导致 cutoff divergence 仅 −∇χ·v；d(χv)=χ dv+dχ∧v；Hess U 项写成 (Dv−Db)/D，v^T Dv v 的 cutoff 分部仅余 −.5 E||v||² v·∇χ²。先由 Young 吸收未知 ∇v cutoff 交叉，利用实际有限 b 下 v 四阶矩（前述 Lyapunov/Malliavin）、Db 二阶矩、物理 dv 二阶矩，以及 ||∇χ||∞=O(1/R) 获得统一 cutoff 的 Dv 二阶界；再取极限，交叉与 cutoff 边界趋零，恢复精确恒等式。这里 R 是状态截断半径，与整数 UV cutoff 记号无关。

## 3. 代入真实物理 curl，得到 current strain 与场加权矩

前文已证物理 Dv−Dv^T = −2g[K,M_φ]（符号按矩阵约定，不影响范数），M_φ=P 乘 φ P。因为实际 Fourier 基 ∑ e_i²=N，
  ||M_φ||_HS²≤N||φ||₂²,
  ||[K,Mφ]||_HS≤2Λ²||Mφ||_HS.
结合实际 Db 上界，得到
  D E||Dv||_F² + E||∇_space v||² + (u/4)E||φ v||²
  ≤ (D/2) E||Dv−Dv^T||_F² + M_b E||v||²
  ≤ 8g²Λ⁴ DN E||φ||² + M_b E||v||².
先前真实物理矩 D N≤C、E||φ||²≤C、Hodge current energy E||v||²≤g² E||P|∇φ|²||²≤C g²。因此固定 g、u、Λ 与有界 r：
  D E||Dv||_F² + E||∇_space v||² + (u/4) E||φ v||²
    = O(g²(1+g² log²(R+2))).
特别相位空间 current strain 的真实 Dirichlet 矩 D E||Dv||² 不需支付完整 N 模数，也无未知 Hess(logρ) 假设。空间 ∇_space v 指 v 向量映射回原物理带限场后的梯度；φ v 是同一点的物理场逐点乘积，不是某单一 Fourier 标量乘全 v 的范数，两者须区分。

## 4. 可与实际非交换生成元的 strain 形式直接配对

H 为实际对称标量 Dirichlet 生成元，A=v·∇。对共同核心上的标量 f,g，积分分部且 ∫ v·∇(∇f*·∇g)ρ=0，
  ⟨f,[H,A]g⟩=D E[(∇f)^* (Dv+Dv^T) ∇g].
故有一致的真实 strain L² 成本：对 ∇f,∇g 有界的单帧 Gaussian-smoothed bounded camera tests，
  |⟨f,[H,A]g⟩|≤2 sqrt(D) sqrt(D E||Dv||²) ||∇f||∞ ||∇g||∞.
物理三维 D~b^-3、各白化低坐标 gradient scale ≤C b^1/2，得到未规范化物理 commutator numerator O(g b^-1/2 sqrt(1+g² log² b))。这控制的是具体低坐标测试的 **[H,A]**，不是完整生成元 skew norm；若再引入临界时间重标度、高阶 resolvent 或随机 propagated gradients，必须付全部相应的权重。

与上一隐藏预测 transpose 形式中若出现 [A,R]=λ(ζ+H)^-1[H,A](ζ+H)^-1，可据此定价实际 strain，而不能继续把物理反对称 curl 当作 Dv 的对称部分。后续仍要按真实方向控制加权的 2-form inverse、conditional covariance、低频与长时间 area。没有证明 θ>0 或 Gate D。纯数学工作，未新增物理轨迹。
