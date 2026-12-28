# 真实概率流的物理 Lie–Hodge 逆方程与高壳余项尺度
**原真实三维 calibrated continuous Galerkin，固定物理驱动；** 不使用 Gaussian stationary density 替代，不增采数据。假设 scale path 的有界物理 r,H（原固定物理参数，或有界临界校准），沿用上轮统一径向矩。目标是低模真实 current 的逆能量以及实际时间规范。以下只封闭部分实际余项，Gate D 未过。

## 1. 不用未知 Hess(logρ) 的精确实际电流方程
令 w=∇logρ，v=b−w，真实 reverse generator L†=Δ+(w−v)·∇，真实 stationary ∇·(ρv)=0。d 为 configuration-space 微分形式 exterior derivative，δ_ρ 是 d 的 L²(ρ) 伴随；2-form 按 antisymmetric matrix、inner product ½Σij。因 dv=db（score 是梯度），逐分量计算
 (δ_ρ dv)_j=−Δv_j−w_i∂_i v_j−(∂_j w_i)v_i
              =−L† v_j−(Db v)_j.
其中第二等号只用 ∂_j w_i=∂_i w_j 与 w=b−v。定义实际 forward 1-form 与2-form 生成元
 Q1=L+Db^T,
 Q2 ω=Lω+Db^Tω+ω Db.
它们是 additive diffusion 的 Lie derivative on covectors，具有 d L=Q1 d、d Q1=Q2 d 的 exact differential-form identities。取 true-ρ adjoints 得 δ_ρ Q2*=Q1*δ_ρ。因此
 **−Q1* v=δ_ρ db**。
实际物理 curl db 仅 active β 贡献，完整 quartic、质量、H 不产生 curl。未知 steady Hessian 完全被 actual physical Db 和 reverse L† 取代。对任意 smooth vector test U，
 〈v,−Q1 U〉_ρ=〈db,dU〉_ρ.
若存在合法 inverse Q1，可用 actual forward tangent flow 直接付款; 不假设 1-form spectral gap。若相应 semigroups 合法且 integrable，有限 t 版本
 S_T=∫₀ᵀ exp(s Q2*) db ds,
 δ_ρ S_T = v−exp(T Q1*)v.
这把真实 current 的 H^-1 低模行问题变成物理 curl 的有号 2-form transfer 与 terminal 剩余。不需把逆过程漂移猜成 Gaussian；若 form semigroup 不具全域可积性可先停时定位再付 boundary error。

## 2. 真参考 tensor 的 exact actual residual
令 Q_G2 为 Gaussian OU generator on 2-forms（数学 reference，a_p=K_p+m），取 S_G=(-Q_G2)^-1 db。物理 curl 的 p,q Fourier 系数幅值 2g|Kp−Kq|X_(p−q)，因此 S_G 正是上一轮 explicit linear antisymmetric form（整体符号按 exterior convention），分母 a_p+a_q+a_(p−q)。已证 true ρ row H^-1² ≤.0768 under physical packet。定义 δb=b−b_G。
真实 Q2*−Q_G2 的漂移差为 b†−b_G=δb−2v，Jacobian 差全保留。由于 S_G 线性，
 R_S=db+Q2* S_G=(δb−2v)·∇S_G+Dδb S_G+S_G Dδb^T.
并且
 **−Q1*(v−δ_ρ S_G)=δ_ρ R_S**。
这不是 Gaussian perturbation assumption；对真实未知 steady ρ 仍精确。v 只进入线性 derivative term，未知 Hess(logρ) 不出现。仍需要真实 Q1/Q2传播、signed row inverse 与所有物理 Jacobian 余项，不能用 Gaussian denominators 当实际逆。

## 3. 实际 UV 全漂移矩的统一物理尺度
配置 K=−Δ_x。令 B_∇=∫φ²|∇φ|²，A_∇=∫|∇φ|⁴。这里有 exact deterministic finite Fourier inequality
 A_∇≤11 Kmax B_∇.
证明：M=∇φ⊗∇φ；分部积分 A_∇=−∫φ∇φ·(div M+½∇tr M)，M Fourier bandwidth≤2sqrt Kmax，M↦Mq+(tr M)q/2 的 Frobenius norm≤sqrt11|q|/2。Cauchy 即证。故
 |〈KX,β〉|≤ |g|sqrt(11Kmax) ||KX|| sqrt B_∇
             ≤½||KX||²+(11g²Kmax/2)B_∇.
实际梯度能量 ½〈X,KX〉的 stationarity（保留 full Galerkin quartic integration by parts）给
 ½ E||KX||² + (1−11g²Kmax/u)u E B_∇/2 ≤ Tr K+|r|E||∇φ||².
固定 g²Kmax/u=81/2500=.0324，故括号 c=0.6436>0。用 E||X||²≤C R（上轮 actual radial），Kmax=9R²、N≤9R³、|r|≤c_r R²，得
 E||KX||²=O(R⁵), u E B_∇=O(R⁵),
 E||β||²≤11 g²Kmax E B_∇=O(R⁵).
此为真正 active ρ 的物理 UV 梯度矩，无需知道它的 Fourier covariance 或 true LSI。

真实 gradient potential U 含所有 r,u,H，L U=Δ_state U−||∇U||²+β·∇U。真实 trace ΔU=TrK+rN+(uN/2)||X||²（H second derivative zero）。Young 与 stationarity 得 E||∇U||²≤2 EΔU+Eβ²=O(R⁵)。因此
 E||b||²=O(R⁵), E||δb||²=O(R⁵), E||v||²≤E||β||²=O(R⁵)
最后一项用 actual-ρ current 为 β 的加权 solenoidal projection（真实 score Fisher 可用 cutoff stationary integration 与漂移 L² 定价，无需密度替代）。这些矩的常数可明确、跨 R 有界。

例如之前物理包 |r|/R²≤.17、|H|/R^2.5≤.15（若未来校准保留）、R≥3、E Z≤16R：下列是保守上包（单位 R⁵） E||KX||²≤210.96, u E B_∇≤327.782, Eβ²≤116.822, E||∇U||²≤329.883, Eb²≤893.410, E||b_G||²≤425.261（m≈2.9078）, Eδb²≤2637.35, E||δb−2v||²≤6209.28。它们不推出 uniform total current energy，本来该能量随 UV 增长。

## 4. 高壳 row 的第一预条件价真 R-uniform，但未闭合全部物理式
固定低 Fourier p，令 l=p−q，保留 |l|≥η R（η>0 fixed）。对任一向量 z，(z·∇)S_G 的 p,q entry 係数≤2g z_l。若仅作为代数 preconditioner 以 Gaussian denominator (a_p+a_q+a_l)^-1 再乘，
 EΣ_q |[(z·∇) S_G]_{pq}/(a_p+a_q+a_l)|² 1_|l|≥ηR
   ≤4g² E||z||²/(81η⁴ R⁴).
取 z=δb−2v，§3 的真 ρ 矩给 ≤0.3680 η^-4（复 row；true translation invariance 使 real linear row 期望同）。质量差部分 Dδb=(m−r)I 也仅乘 2(m−r)/(a_sum) 高壳有界，再用 actual reference row L² bound。**这是实际物理余项的两个真实 uniform preconditioning prices；不是实际 Q2 inverse 或完整 residual bound。**

三大未付项：(i) quartic Jacobian −uPφ²P/2 及 active Jacobian 的 S_G matrix compositions，需要 signed convolution/weighted row estimate（不能用不随 cutoff 有界的粗 Fourier Lp projector）；(ii) |l|≪R 的低壳 residual；(iii) actual Q2 inverse 与端点 exp(TQ1*)v，不能沿用 Gaussian decay。特别是最近实际 interacting dominant triad 的条件低均值仍未排零，说明仅高壳付款不够。
无物理新采样/确认；不宣称低模真 current H^-1、真实 τ、θ 或 Gate D 通过。

## 5. 避开球 cutoff 的 sharp Lp 障碍：实际 active Jacobian 高壳价也可一致控制
使用一个**仅数学 reference**的 smooth tensor S^sm_{pq}=Θ_{pq}S_G,pq，Θ=θ(p/R)θ(q/R)θ((p−q)/R)，θ compact smooth radial even、在 |x|≤3/4 为1、|x|≥1 为0。此保持 antisymmetry。真实 drift/physical projector 仍为原 sharp 球，绝不改变模拟器。−Q_G2 S^sm=Θ db，故多出显式 (1−Θ)db，Gaussian algebraic preconditioning 后为 (1−Θ)S_G，真实 row L²仍一致有界。上一节 z·∇、mass 行的上界继续适用，因为 Θ≤1。

固定 p low，考虑高输出 |p−q|≥ηR，R 足够大使 |q|≥ηR/2。定义 algebraic rate D_pq=a_p+a_q+a_(p−q)，只为定价，不是实际 Q2 inverse。Dβ_{pa}=−18g a·(p−a)X_(p−a)，S^sm_{aq}∝g (K_a−K_q)/(a_a+a_q+a_(a−q)) Θ_aq X_(a−q)。于是
 [Dβ S^sm]_{pq}/D_pq 
 是 g² 乘一 bilinear convolution，两个 field legs l1=p−a,l2=a−q。由于中间 a 的 θ(a/R) 平滑且在边界前消失，可以将 a sum 自由延展到整格点，不使用 sharp-ball Lp bound。q outer projection 只在 L² 下使用。

把 l1/R,l2/R 作连续变量，给 high output 乘 smooth plateau ζ(q/R)（高壳为1，|q|<η/4 时为0）。剥离 g² 后的 multiplier 是 compact smooth rational function（给 inputs 外侧 smooth cutoff；输入 X 本来球内），两个分母均 ≥c_η R²；所有固定阶导数一致有界，参数 p/R、m/R² 处于 compact。周期箱 Fourier series 的绝对系数和 ≤C_η（例如积分分部阶数>6）。逐 Fourier series 项只是两个 real-space φ 的平移相乘，故 bilinear output L² ≤ C_η ||φ||₄²。这里不假定球 projector L4 bounded。

对 [S^sm Dβ^T]_{pq}/D_pq，内 S 分母可能有 low a。先从 S_{pa} 提取只依赖 l=p−a 的 order-zero linear multiplier
 (Kp−K_(p−l))/(a_p+a_(p−l)+a_l).
其分母为 18|l−p/2|²+(27/2)|p|²+3m，分子分解为 −½ denominator 加 at-most-linear numerator。取双周期 torus 的 shifted heat resolvent（p 整数，半整数平移用双周期 Fourier lattice），L4/L6 bounded：常数项直接，linear term 用 ∫₀∞ e^(−ct)∇e^(18tΔ) dt 的 L1 kernel norm（近0 t^-1/2 可积，远端 exponential），θ factors 为 compact smooth scaled linear multiplier（绝对 Fourier coefficient 和有界）。这样得到 ϕtilde=M_{p,R}φ，||ϕtilde||_4≤C_{p,m}||φ||_4。剩余 high output 符号同样 Fourier series 展开，仍得 C_{p,m,η} g²||φ||₄²。**这证明两个真实 active Jacobian matrix compositions 的高壳 algebraic preconditioned row L²² ≤C g⁴ Eρ ∫φ⁴=O(1)**，对实际 ρ 成立。真实 radial stationarity 给 c u E∫φ⁴≤N+|r|E Z+|H|E√Z=O(R³)，确有 E Q=O(R²)，g⁴=O(R^-2)。无需 Gaussian fourth moments。常数依赖 p,m,η，没付到足够小，仍不是实际 Q2 inverse。

真实 quartic Dδb_{pa}=−(u/2)(φ²)_(p−a) 的同样 Fourier-series proof（smooth S 消除 sharp intermediate 扔掉问题），给 preconditioned row L² ≤ C_(p,m,η)(u|g|/R²)||φ||₆³。因此若能证明真实 stationary **E∫|φ|⁶=O(R³)**（固定物理局域六阶矩无增长），quartic 高壳也 O(1)；u²g²/R⁴=O(R^-3)。当前实际 gradient/potential stationarity 只直接控制投影 Pφ³ 的 L²，不能把它冒充全 φ³ L²；需另证 uniform local sixth moment。即使这一项成功，low-shell、实际 2-form inverse、端点、相机动态投影仍需付。此 § 是新的 actual uniform structure 和明确物理矩门槛，不是 Gate D。
