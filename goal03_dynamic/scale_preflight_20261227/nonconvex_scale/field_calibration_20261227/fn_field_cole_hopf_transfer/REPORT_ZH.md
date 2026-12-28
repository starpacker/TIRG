# R5 实际被动 Gibbs：投影 Cole–Hopf 法向三次 Galerkin 边界余项的 H⁻¹ 与条件相机界

**状态：真实偶被动 Gibbs、实际 binary 参数、固定 R5、明确法向三次 C2 余项严格 transfer。** 不是原有限主动驱动的全余项，不是 RG 指数证明，不改变冻结相机，不加物理样本。依赖上游 COLE_HOPF_BOUNDARY_COMMUTATOR.json / PROJECTED_COLE_HOPF_RG_MATCH_ZH.md 的 projected coordinate 恒等式。这里独立重建系数，采用实际 g² 与 3/12500 的相对差 2.2262595062e−16，r,u,m 与先前实际二进制模型一致。真实被动密度比较 D2≤1.205727436382,D4≤1.532160859907,D6≤1.995267486160,D8≤2.778613830253（fn_field_R5_primal 的已证 upper）。没有用 Gaussian 替换 μ。

## 1. 边界高腿专用加权散度

谱 W_R={q:|q|≤R}, K=9|q|², λ=K+m, s=1/λ。固定非零相机波矢 k。B_R(k)={l∈W_R:k−l∉W_R} ⊂ {|l|>R−|k|}。原 C2_k=−g²P[φ(I−P)|∇φ|²]_k 扣除 Gaussian Wick 线性项之后，法向三次词 t 的 coeff c_t 由 9g² p·r 跨有序 l,p,r 合并而来，每词至少一条 B_R(k) 腿。

对 t 中边界腿 l 的重数 m_l，定义 covariant vector F_{l,t−l}=c_t m_l/(Σ_{j∈B}m_j λ_j)。Gaussian δν F=C exact，逐词核验。其 ∥F∥²ν=Σ c_t² mass(t)/(Σ_B m_l λ_l)；如果 B 改为全部腿，就是真 Gaussian ∇Aν⁻¹C。边界版的 F 全只在高腿索引，R5 对三相机 k 均与 A camera 支持不交。

真实 U 的 drift difference D_l=∂U_l−λ_lX_l=ℓX_l+u/6 :φ³:_l（ℓ=.001760049961708816）。因此
C=δμ F−R_D, R_D=Σ_l D_l F_l.
真实非零 charge k test 在给定零模 x 的条件期望严格为零，由 translation invariance；高模 conditional Hess≥9+r≥7.01840516847528。因此
∥C∥_{H⁻¹(μ)}≤∥F∥_{L²μ}+∥R_D∥_{L²μ}/sqrt(9+r).
该结论适用于 complex charge 的 joint real/imag。更重要：边界版支持不交相机，故对任意相机方向 test w（先 smooth bounded 后以 L² 延拓）Eμ[w δμ F]=0，亦即 **Eμ[C|A]=−Eμ[R_D|A]**。这是实际被动相机条件消除，而非 Gaussian 独立性假设。

## 2. 真 residual 的精确 charged Wick 计算

D_l×两腿 F_l 正规序给出 degree5（rank3 appended）、degree3（rank2 appended + ℓ explicit）和 degree1（两收缩、线性单收缩）。degree1 精确为 α_k X_k；α_k=u Σ_{l,(a,b)} F_{l,(a,b)}s_a s_b + ℓ Σ_{l,t containing −l} F_{l,t}s_l。全部系数用 rational binary参数，不抽样。

原 native sym/mixed overlap 的目标 charge 由 0 改为 k；保留正项绝对质量浮点误差 guard 1e−6，long double 至少64-bit mantissa，exact rational input 转为35位 decimal。6 个非零 charge 独立小模型直接有序 Wick 词方差及 cross 对比通过；另有 5 模 9 词独立 labeled-slot Wick 乘积 fixture 对 residual 装配逐值相等。Gaussian 正规序各 degree orthogonal；Hilbert-valued HC 与 μ/ν Dp transfer：
∥F∥²μ ≤ D_p Σ_n ((p+1)/(p−1))^n ∥F_n∥²ν。各 p=2,4,6,8 最小 upper，所有舍入向外。

三列 k=(1,0,0)/(1,1,0)/(1,2,0)：
- full OU ∥C∥H⁻¹μ≤1.17721101e−4 / 1.47510207e−4 / 2.11691256e−4。
- boundary-only ∥C∥H⁻¹μ≤1.55169815e−4 / 1.98773450e−4 / 3.02388950e−4。
- boundary-only actual conditional ∥E[C|A]∥₂≤7.34358525e−5 / 1.02396867e−4 / 1.79815504e−4。
- R_D 的 Wick1 α_k = +4.32675411e−5 / +6.54274583e−5 / +1.18234077e−4。这是原 C 已 Wick 减去线性项之后的 **另一个** 在真散度变换生成的线性贡献，不可假装不存在；若在 RG 中证明能吸收，则 C+α_kX_k=δμF−R_D^{(3,5)}。现仅数学拆分，不宣称物理 renormalization 已做。
- 该拆分后 boundary H⁻¹ upper 1.53686667e−4 / 1.97441865e−4 / 3.01502235e−4；camera conditional upper 在 ACTUAL_GIBBS_TRANSFER.json 一并保留。

令 I 为对称边界 B∪−B 以外的 interior 观测，A⊂I。shell conditional BL gap min(K_l+r)≥151.018405168/124.018405168/79.018405168。
C−E[C|I]=δμ F−(R_D−E[R_D|I])；线性 X_k∈I 自动消失。对任意测试，条件 Poincare 给出 shell-centered H⁻¹≤∥F∥₂+η_shell^−1/2 ∥R_D^{(3,5)}∥₂，分别 **1.33106116e−4 / 1.68999909e−4 / 2.54478455e−4**。不能将 centered bound 搬给未中心化 C；条件均值单独支付。

## 3. R→∞ 条件式（不是实际无条件 RG 定理）

固定 k、m 正常界、g²∝R^-1、u bounded，边界 |l|∼R。上游 C Gaussian H⁻¹²=O(R^-1)，且 boundary flux 同阶；每 F 系数 ≤O(1/R)。最高 degree5 residual 的平方 norm 由有限 C(5,2) splits 上界 ∑_{l,t} |F_l,t|² mass(t) C3(l)，C3(l)=Σ_{p+q+r=l} s_p s_q s_r=O(1) 对 |l|∼R（一腿 ≥|l|/3，Σs=O(R)），故 O(R^-1)。

degree3 单收缩固定未删腿 b 的系数 ≤C/R Σ_{a:k−a−b∈B}s_a≤C log R/R。证明：被平移的固定宽球壳与半径 t 球的交在 unit cube 增厚后体积 O_k((t+1)²)，因为任意半径≈R 的球面与 t 球交面积 O(t²)（若球心距≥半径一半用球冠公式，否则非空要求 t≥半径一半）。分 dyadic t，s_a=O(t^-2)，每壳 O(1)，总 O(log R)。固定 k 的 C3(k)=O(log R)：按最大模 dyadic L 分类，有两条腿≥cL，一条腿求和 Σ_{|q|≤L}s=O(L)，另一条计数 O(L³)，两权 O(L^-4)。故该 degree3 residual variance O(log³R/R²)。ℓ explicit cubic variance≤C ℓ²R^-2 ∥F∥²=O(ℓ²R^-3)，如果 ℓ_R=O(R) 不改变主界。

两收缩线性 α_R 有一般 bound O(1)（边界 R² 个、C2(high)=O(1/R)、Fcoef O(1/R)），ℓ 单收缩部分 O(ℓ/R)；非线性余项不等于自动消失的 counterterm。在线性拆分之后 Gaussian residual norm O(R^-1/2)；若实际 μ_R 的相关低 chaos Lp comparison 有统一常数或增长够慢、nonzero-charge gap 有控制，才可传到实际 μ_R 的 H⁻¹ shrinkage。全局 Dp 密度在三维连续极限并无当然 uniform 性，不能从 R3–5 比较推断。若 shell conditional curvature ∼R²（例如 r_R=o(R²)），实际 shell-centered residual fee 再多一个 R^-1；但 interior conditional mean 仍需独立控制。真实有限驱动密度和高阶 g 余项、相机 readout RG 本征场匹配全部未付清，因此无 θ_A−θ_B 或 Gate D 判决。

复算：g++ -O3 -std=c++17 charged_sym_overlap.cpp -o charged_sym_overlap；g++ -O3 -std=c++17 charged_mixed_overlap.cpp -o charged_mixed_overlap；python transfer.py；python residual_fixture.py；python centered_shell.py。
