# 真实固定物理驱动：统一径向矩与实际稳态下反对称参考流的低模逆能量界
**实际相互作用 continuous Galerkin 生成元**，非 Gaussian 分布替代。以下 uniform statement 假设原 scale path 的物理 r,H 有界，即 |r_R|≤c_r R²、|H_R|≤c_H R^(5/2)；固定物理 r,H 或有界临界校准满足。保留实际 u_R=R/3、g_R²=3/(2500R)、Kmax=9R²、D=1；无物理采样。Gate D 与真时间规范仍待证。

## 1. 实际稳态所有固定阶归一径向矩跨 R 有界
令 Z=||X||²=∫φ²（体积归一1），Q=∫φ⁴≥Z²，N=Fourier 球实维数。真实 active β=g P|∇φ|² 并不正交于 X，但精确分部积分
 〈X,β〉=g∫φ|∇φ|²=−g/2∫φ² Δφ
 ≤ (1/4)||∇φ||²+(g² Kmax/4) Q.
因此
 〈X,b〉≤−(3/4)||∇φ||²−c u_R Q+|r_R| Z+|H_R| sqrt Z,
 c=1/6−(g_R² Kmax/u_R)/4=1/6−81/10000>0.
这是实际 quartic, active, H 全物理，不需要把 g 当小或 ρ 当 Gibbs。有限 R 的径向 Lyapunov 给非爆炸、唯一正稳态和所有所需矩，已有协作审计。本处将其提升为适合固定物理 UV 的**统一 scale 矩**。

LZ≤2N−2c u_R Z²+2|r_R| Z+2|H_R|sqrt Z，L Z^p=p Z^(p−1)LZ+4p(p−1)Z^(p−1)。在真实稳态积分（用截断 Lyapunov合法化），归一 z=Z/R，
 (c/3)E z^(p+1) ≤[N/R³+2(p−1)/R³] E z^(p−1)+c_r E z^p+c_H E z^(p−1/2).
R≥3 时格点单元覆于半径 R+sqrt3/2 球，N/R³≤(4π/3)(1+sqrt3/6)^3<9。设 M=||z||_(p+1)，Hölder 给
 (c/3) M² ≤ 9+2(p−1)/27+c_r M+c_H sqrt M.
右边阶至多1，故对每个固定整数 p≥1，真 ρ_R 的 ||Z/R||_(p+1) 有全尺度有限上界（不出现 N_R 增长）。这不证明低模 variance 或 gap uniform，更不证明 z_dynamic=2。

举原已有 R3–5 参数中 |r_R|/R²≤.17、|H_R|/R^2.5≤.15。这若在未来 physical calibration 保持，即对 p=1，M<16（c/3*16²>9+.17*16+.15*sqrt16，且差在16以后增加）。因此 Eρ Z≤16R。仅使用参数包界，不将经验校准当临界证明。

## 2. 真实未知 active ρ 下的显式参考 Hodge 行仍有 uniform H^-1
令 a_p=K_p+m，m>0 任意固定。早先 Gaussian Hodge 代数给 linear antisymmetric operator
 (S d)_p=Σ_(q+l=p) [2g_R(K_p−K_q)/(a_p+a_q+a_l)] d_q X_l.
这里仅把该显式反对称 form S 当 true-ρ reference，**不宣称其 Gaussian 加权散度等于实际 current**。系数绝对值≤2|g_R|，固定 p 的每个 q 对唯一 l，故复 Fourier row norm²≤4g_R² Z。真实正交 cosine/sine 单位行由 ±p 组合，Cauchy 保守上界 8g_R²Z（零模上界也成立）。
ρ 任意真实正 smooth steady law，定义正加权散度 δ_ρ=ρ^-1 div(ρ ·)。反对称 S 的加权 row divergence V_ref=δ_ρ S 是严格 true-ρ solenoidal（δ_ρ²S=0，无需知道实际 score 的表达式）。对 real unit linear f，reference anti-current 源 V_ref·∇f=δ_ρ(S^T ∇f)，忽略整体符号不影响 norm。记真实 symmetric Dirichlet A_ρ=−ρ^-1 div ρ∇。由 variational IBP
 ||A_ρ^-1/2(V_ref·∇f)||² ≤ Eρ ||S^T∇f||² ≤8g_R² Eρ Z.
结合 §1 得 **真 active ρ 的 reference current 低模 H^-1² 全尺度有界**。在前述物理包界下 ≤8*(3/2500)*16=.1536。无需全场 density closeness、Gaussian Wick 或假定 uniform Poincaré。这是比 Gaussian UV H^-1 常数更直接对真实时间规范有用的 actual steady half of proof。

## 3. 必须保留真正的余项：不能将参考行冒充实际物理 current
实际 j=b−∇logρ，令 b_pass=−∇U、χhat 任意显式梯度势，Y=B−∇χhat−δ_pass S，a=∇logρ−b_pass−∇χhat。实际反对称 weighted divergence 与 passive reference 的差为 S(∇logρ−b_pass)；因此 j=V_ref+P_sol^ρ q，其中 q=Y−S∇χhat−Sa，源于 exact j=δ_ρ S+q−a；a 是梯度被正交投影消去。不能在未知实际 ρ 下删除 q 或以 Gaussian moment 定价。目标是真实际低模 residual
  ||A_ρ^-1/2[(j−V_ref)·∇f]||≤C_uniform.
若完成，并证 Varρ f≥c>0，则代理的 actual skew generator T 与 A_ρ 的 variational inverse
 τ_int(f)≥Varρ f/[1+||A_ρ^-1/2 T f||²]
给工程低模 τ lower uniform。还需 actual symmetric gap 或直接 resolvent upper、相机动态响应阶、τ_R 的 convergent normalization，才有真实 θ。现阶段只严格完成 reference part；真正 q 的条件逆能量与真实低频 spectral overlap 未付。此结果不允许把 θA−θB 宣称已证。

无新增模型样本；数学证明所用的 actual radial parameter scales 都明确写出。

## 4. 利用真实平移对称再降一半，并覆盖任意线性相机组合
有限 R 的原 homogeneous 物理 generator 和零模 H 对任意空间平移 commute，唯一真实稳态 ρ 也严格平移不变。S(T_yX)=T_y S(X)T_y^-1，所以 Eρ[S S^*] commute with all translation characters，在复 Fourier 基下严格 diagonal（cos/sin pair 同 eigenvalue）。因此在**任意 unit real linear f**（不限单个 mode、任意原相机线性组合）上，E||S^T∇f||² 是各 complex row norm² 的凸组合，不必支付 ±p Cauchy factor2。改进为
  ||A_ρ^-1/2(V_ref·∇f)||² ≤4g_R² Eρ Z ≤.0768
在前述有界物理参数包下。真正实际 j−V_ref residual 仍待定价。对于 non-linear f 不能从这一行 bound 宣称 uniform full sector。
