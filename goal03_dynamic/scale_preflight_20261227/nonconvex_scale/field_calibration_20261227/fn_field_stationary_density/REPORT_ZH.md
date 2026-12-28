# R5 实际有限驱动稳态：熵闭合障碍、尾部特征势及可行性

**状态：非微扰数学结构及严格负证书；没有实际 ρ 对 anchor 的小误差数值上界。** 原 R5 binary 参数、同冻结模型，不采样、不修改相机、不宣称 Gate D。已证 sin χ_M5 参考 F L2≤.395853667（前包）；它本身不等于实际稳态 norm。

## 1. 熵法的精确闭合及标量径向 cutoff 的致命障碍

ν=e^(χ_M)μ/Z, χ_M=5 sin(χ_G/5)。对真实 h=dρ/dν，参考的 δνB 非可逆部分在 ν 下无散；残余 F=β−∇χ_M−δνB。真实稳态 Fisher I(h)≤Eρ F²。若 ν LSI Ent(h)≤I/(2α)，并有 Eν e^(aF²) 有限，则熵不等式给
(2α a−1) Ent(h) ≤ log Eν exp(aF²)，需要 a>1/(2α)。不是将 EνF² 偷换成 EρF²。

对于所有标量径向 cutoff B_b=B/(1+||X||²/b)（b≥0）：
- 偶被动积分分部 E x U_x=1, E U_x²=r+u/2 E||X||²；用已证 CV 得 E||X||²≤6.339568154，从 Cramér–Rao 得 Varμ(x)≥.30290375998；Hölder exact Gaussian x⁴ 得 Eμx⁴≤.92362756773。
- χ_M 奇，pair X 与 −X：对任意 c，paired density ×(x−c)² ≥x² sechχ_M；sech z≥1−z²/2。χ_M≤|χ_G|，用已证 Eχ⁴≤.00633174，cosh positive series 给 Z≤1.02398698653。因此 Varν(x)≥.25846724783。LSI implies Poincare，故 α≤3.86896215428，必要 a>.129233623918。
- 取纯高实 cosine rays p=(2,2,0),(5,0,0)，K=72,225；2p,3p 超出谱球，规范 ||X||=R，X_p=X_-p=R/√2。χ_G=0，∇χ_M=∇χ_G；U4/R⁴=u/16，∂U4_p=(u/4)R²X_p。真 Gaussian Hodge B_{0,p} 方向使 F0/R²→g t_K (K+m−ub/4)，t_K=2K/(2K+3m)。任意 b，最大绝对系数≥g(K2−K1)t1t2/(t1+t2)≥1.13957009887；于是 a>.080213354056 的 exp(aF²) 矩发散。严格化：取 ray 周围横宽 R^-3 的管，χ_G=O(R^-1)；leading F 与 U4 一致，体积仅多项式衰减，不阻止指数发散。
- **两个区间不相交**。该 scalar radial cutoff 家族的 entropy-exponential 方法即使有最佳 LSI 常数也不能闭合。不是证明真实 density 不接近 anchor，也不排除有号 form/适应性尾部方法。
- 若改为 mode-adaptive 但尾部 B 的二次 leading limit 与 sin phase 无关，六高腿 triad ray ((−4,2,2),(−2,−2,4),(−2,4,−2),(2,−4,2),(2,2,−4),(4,−2,−2))（系数均1）得到 χ3=6.69251522，||∇χ3||²/M4≥.7466909754。cos phase 沿 ray 交替 ±1，两极限 F 至少一方 norm≥||∇χ3||，必要 a≤.09300292455，同样与 .12923 不相交。适用此明确 phase-independent 家族，不是所有可能 cutoff。

## 2. 根提出的尾部特征势 χ∞：光滑性与能量界

Q=U4=u∫φ⁴/24，β2=gP|∇φ|²，x_t 由 ẋ=−∇Q。定义 f=β2·∇Q（degree5），χ3(x)=∫₀∞ f(x_t)dt。
- Q≥u||x||⁴/24，上界亦为有限定维 quartic；半径 ∼(1+t)^-1/2。Hess Q≥c_R||x||² I：两个非零 finite Fourier trig polynomials 的乘积不可能 a.e.为零，单位球紧致。Variational J(t,s)≤C[(1+s)/(1+t)]^γ 某 γ>0，取 γ<1/4。D^j x_t=O(t^((j−1)/2−jγ)), j=1,2,3，由 variation of constants 及 ∇³Q∼t^-1/2、∇⁴Q 常数。D^j[f(x_t)]≤C t^(-(5−j)/2−jγ)，j≤3 全可积（j3 为 t^-1−3γ）。故 χ3 C³ on compact annuli；homogeneous degree3、奇性，且 ∇χ3·∇Q=f 精确。
- v∞=β2−∇χ3 与 ∇Q 正交。B∞=(∇Q⊗v∞−v∞⊗∇Q)/||∇Q||² 选适当 covariant sign，degree−1 C²，−B∞∇Q=v∞。在固定有限半径光滑 splice sin χ/linear B 与 χ3/B∞。尾部 F 仅 O(R)：B∞ 与 lower ∇U2/∇χ3 的乘积为 O(1)/O(R)，div B∞=O(R^-2)。因此在 quartic confining anchor 下 E exp(a F²) 对所有有限 a 存在，确实根治径向 cutoff 的 mgf 发散。
- 更强定量尾势：M_ij=∂iφ∂jφ。积分分部 ∫|∇φ|⁴=−∫φ∇φ·[div M+.5∇trM]。每个 M Fourier |q|≤2 sqrt(Kmax)，对称矩阵 map Mq+.5 tr(M)q 的 Frobenius op norm≤sqrt(11)/2·|q|（q=e1 第一行权1.5,.5,.5）。故 |||∇φ|²||₂²≤11Kmax∫φ²|∇φ|²。令 Q2=ΣK |X|²/2，沿 quartic flow dQ2/dt=−u/2 ∫φ²|∇φ|² exact（projection 与 gradient energy 配对不变），∫||∇Q||²dt=Q(x)。Cauchy 得
  **|χ3|≤sqrt(22g²Kmax/u) sqrt(Q2 Q)≤.422137418385 (Q2+Q)**。
  所以尾部（不计低质量二次项）至少保留 .577862581615 的 positive energy，避免巨大 cubic tail 凭空把远处新井做深；p2 relative-to-even density 也有统一尾 majorant（2*.422<1）。

## 3. 存在 LSI 不等于得到可用数值拓扑

真实偶被动 μ 的简单显式 LSI：scalar Vκ(z)=u z⁴/24+(r−κ)z²/2，替换为凸包（±sqrt(6(κ−r)/u) 间 flat），再加 κ z²/2。积分 perturbation osc≤3(κ−r)²/(2u)，归一化体积1。BE + Holley-Stroock 给 α≥κ exp[−3(κ−r)²/(2u)]，取 κ=.24905542818 得 **α≥.00282767537492831**。sin M5 直接有界 tilt 只给 α≥1.28376263412853e−7；用此下界的熵闭合需 a>3.8948e6，显然不是直接可用小误差。根的更强 Poincare gap 不自动等于 LSI：two-scale entropy derivative 要 Cov(f²,U_x) Fisher 型控制，而不是 Poincare 里 Cov(f,U_x)，U_x 局部梯度无界。

对任意固定有限 splice 的 Ustar=U−χstar，χ3 Hess=O(R)，Q Hess≥c_R R²，故 Vstar Hess 在足够大 R 一致正，全球有限下界。存在有界 radial convexification：若 Hess≥κ 有界球外、全局≥−L，取 b(x)=A R_b²(1−e^(−||x||²/R_b²))、A≥2(L+κ)，R_b≥2R0 使内区正 Hess≥L+κ；再增大 R_b 使 b 负径向 Hess 开始处 Vstar Hess≥κ+A（b负 Hess 绝对值≤A）。Vstar+b κ-strongly convex，Holley-Stroock α≥κ e^(−A R_b²)>0。实际最小 Hess quartic c_R 可以用 Fourier Laurent polynomial Mahler coefficient bound 粗下界：转为各变量 degree≤10 多项式，|coeff|≤∏binom(10,i) Mahler(P)，递归一变量 Jensen；||P||₂≤2^30 Mahler(P)，Mahler multiplicative，故 ∫φ²v²≥2^-120||φ||²||v||²。如此 gross explicit constants 使凸化半径/osc 极大，不能宣称实际 α 强。需要局部更锐 conditional LSI 或 signed form。

Splice 半径 S 不可盲目加大：由上述 tail bound，S→∞ 时 p2 reference density、reference F² 可通过 dominated convergence 回到 sin anchor（transition 仅多项式）；但对于任何固定 a>0，E exp(a F_S²)→∞（Fatou），因为 interior 的 sin/linear-B residual 在高 cosine ray 有 −g t_K u R⁴/4 leading，quartic tail 不足支付 exp(a R⁸)。故须有限优化 S 和实际 mgf，不能把 .39585 的 reference norm 与尾部 exp moments 分开拼成小实际熵。

## 4. 更高阶尾 transport 可改善 mgf（建议，未验证）

使用 full ∇Ustar 而非仅 ∇Q 定义 B_tail 匹配 v 的全切向分量，残余仅 radial defect (v·∇Ustar)/||∇Ustar||² ∇Ustar−div B。χ3 消 degree5。可加 degree2 偶势 χ2，沿同 quartic flow 解
∇χ2·∇Q=−β2·∇χ3+||∇χ3||²
（degree4 RHS），消 radial degree4，得到 F O(1)。χ2 精确积分 C²（j2 integrable t^-1−2γ）；若还需 χ1 degree1 进一步消 degree3，正则性可能更困难。有限时间 χ2^T 保留 C² 且 terminal residual homogeneous4 coefficient 随 T→∞ 为 O(T^-2)，故可让尾 O(R) 系数任意小。χ2 非奇，reference normalization/density 必须重新付费。尚无此修改后的有限 S、真实 mgf、LSI 数值证书。

**最终边界：** 证明了固定 splice 的实际 stationary entropy upper 形式上有限，且径向旧路线严格不能闭合；没有小的实际 ρ vs anchor 上界，未证明真实有限驱动相机 KL 或 θ。仅靠通用 TV bridge 认证 ~6e−7 bounded witness margin，Ent 甚至需约 2e−13，说明粗全密度路线成本极高。下一步应优先有号 form 对特定 observable，或上述更高阶尾项结合可核验实际 mgf/conditional LSI。
