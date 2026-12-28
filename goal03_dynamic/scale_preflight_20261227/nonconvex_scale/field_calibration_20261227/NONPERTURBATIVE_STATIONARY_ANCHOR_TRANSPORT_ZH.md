# 非微扰实际稳态比较：四次势 transport 锚消除无界误差的结构障碍

范围：实际 finite Fourier Galerkin calibrated continuous M1，原 probe、g,H,r,u 不变，未采新数据。本页构造**参考** stationary comparison 的非微扰数学接口。尚未得到足够小的真实密度误差，更不是实际 KL 或 Gate D。

## 1. 为什么简单 cutoff 的 entropy 法失败

已有 sin χ_M5 有界 Gaussian 势 anchor，真实参考 F L2≤.395854；但 F 在无穷远可 degree4。尝试 B_cut=B/(1+||x||²/M²) 会让 F 变 quadratic。协作者以高 cosine 两条纯态射线 K=72,225 严格证明：任何标量 M，F² 的 quartic Ray 系数足够大，导致 Eν e^(a F²) 在 a>.080214 发散；同时 ν 的真实零模 variance 给 α_LSI≤3.86897，entropy closure 要 a>1/(2α)≥.1292336。两区间不相交。它只是这个 cutoff 家族的不可行性，不是实际主动密度不可控。

## 2. 四次势的 exact nonlinear transport

记 U=U2+U4，U4=u/24∫φ⁴，G=∇U4，B_act=原二次 active drift（去掉均匀 H）。U4 正、凸、齐次4，B_act 齐次2。对任意 x≠0，考虑 quartic gradient descent x_s，ẋ_s=−G(x_s), x_0=x。定义
   χ∞(x)=∫₀^∞ B_act(x_s)·G(x_s) ds .
由 R=||x||，Euler 与 Jensen 给 x·G=4U4≥u R⁴/6，R_s≤ R0/(1+(u/3)R0² s)^(1/2)。integrand O(R_s^5) 故绝对收敛。流的缩放 x_s(cx)=c x_{c²s}(x) 给 χ∞ 齐次3；原 φ→−φ 对称使 χ∞ 奇。
流的 semigroup property 直接给
  G·∇χ∞=B_act·G.
因此 V∞=B_act−∇χ∞ 完全切向 U4 等势面，非近似。

真实有限 Fourier 球使 ∫φ_x²φ_v² 对非零 x,v 严格正（非零三角多项式 product 不可能恒零），单位球 compact 给 Hess U4≥c_R R²I。配合 R_s 上下界，flow Jacobian 有多项式衰减；正则变分证明 χ∞ C³ away origin（独立 agent 审计）。可直接给低阶 growth：若 ||B_act||≤Cβ R²,||G||≤C_G R³,||DG||≤C_H R²,||D²G||≤C_T R，则 integrand 的零/一/二导数上界 C0 R⁵,C1 R⁴,C2 R³。用 convex flow contraction及二阶变分的 ∫R_s bound，|χ∞|≤2C0 R³/(u),||∇χ∞||≤C1 R²/(u/3)，||Hessχ∞||≤[2C2/(u/3)+2C1 C_T/(u/3)²]R。所有常数有限，可从 N,Kmax,u,g 粗估，但若常数巨大不会有数值信用。

在无投影的点态 continuum，另可直接算 χ∞=g/7∫φ|∇φ|²（δ functional 加分部积分）。在实际 Galerkin 则不能照搬：R=1 的两个 exact neutral quintic 约束已经要求同一 cubic shell coefficient 同时为3和4.5（消元 RHS=−9），所以 cube-symmetric polynomial cubic ansatz 不可能恒等满足 transport；必须允许上述真正 nonlinear homogeneous function。保留反例证书，不能把 continuum 公式当真实 finite-mode 解。

## 3. 反对称 reference 在无穷远匹配精确

对 x≠0，设 B∞=(G⊗V∞−V∞⊗G)/||G||²，反对称，由 V∞·G=0 有 −B∞G=V∞。B∞ 齐次 −1，div B∞ degree −2。用光滑偶 radial cutoff，在内侧保留已证 bounded sin χ_G/M 与 linear Hodge B；外侧精确替换 χ∞、B∞。χ_star 奇、C³，B_star 反对称 C²，reference ν∝exp(−U+εχ_star)。quartic U4 控制 cubic tilt，reference integrable；ν/μ 的归一化≥1（奇势、偶 μ）。令 Kε=∇logν·∇+Δ+ε δνB_star·∇；antisym 的 U_star Lyapunov 内积消掉 B∇U 项，故非爆炸 stationary reference。

实际 bε−b_K=εF，F=B_act+H e0−∇χ_star−δνB_star。外部已 exact −B∞G=V∞，故所有 degree2 主导项消去；F只余 H、div B∞、B∞∇U2、ε B∞∇χ∞，阶数分别0,−2,0,1。于是
  ||F(x)||≤C+C'||x||.
与原 sin+linear Hodge 的 quartic F 相比，是**真正全域增长阶的结构改善**。由于 ν tail quartic, Eν exp(a||F||²)<∞ 对任意有限 a>0。避免上一节 scalar cutoff 的 mgf divergence。

## 4. Nonperturbative stationary entropy inequality

ν 的 Hess potential 在足够大半径强正（Hess U4∼R²，Hess χ∞∼R），紧区 Hess 有有限下界。可用 bounded smooth convexification 使 globally uniformly strongly convex，再 Holley–Stroock，故 ν 有某个正 LSI 常数 α（具体数值可能很小，尚未证实）。必须使用真实 α，而非把 prior Poincare gap 当 LSI。

真实 stationary ρ_ε 的 smooth positive density 与相对 entropy/Fisher 局部化（实际 quartic Lyapunov 和 F 线性增长）给
  I(ρ|ν)=ε Eρ F·∇log(ρ/ν)≤ε² Eρ||F||²。
ν 的无散 reference 部分在 entropy 导数中精确消失。若 Ent≤I/(2α)，对任意 a>ε²/(2α)，entropy variational inequality
 Eρ||F||² ≤[Ent(ρ|ν)+log Eν exp(a||F||²)]/a
给出 **actual stationary nonperturbative bound**
 Ent(ρ|ν) ≤ ε² log Eν exp(a||F||²)/(2α a−ε²).
相应 Fisher、TV 与有限 path comparison 可由此推导。所有 a 的 exp moments finite，故不存在上一节的参数窗口空集。这里尚未将 α 与该 mgf 付成有用的数值小量；不能以“有限”冒充达到实际 KL 的微小误差。下一步优先局部精确 reference + tail 结合，定量检验此路是否具备实际效益，若巨额全局常数无用及时转向 signed conditional form。

无新 physical data。本页不是 Jp 主导性证明，而是固定 ε=1 的实际 stationary comparison 可行数学接口。

## 5. 更紧的 transport tail potential bound（非粗 radial）

用实际梯度能量 U2,high=½∫|∇φ|²。令 M_ij=∂iφ∂jφ；分部积分有 ∫|∇φ|⁴=−∫φ∇φ·[div M+½∇tr M]。对 Fourier q（M 的带宽≤2 sqrt Kmax），对称矩阵 M→Mq+(tr M)q/2 的 Frobenius 算子范数≤sqrt(11)|q|/2（旋转 q 至第一轴，第一列 diagonal weights 1.5,.5,.5）。Cauchy 得 |||∇φ|²||²_2≤11 Kmax∫φ²|∇φ|²。沿 quartic gradient flow，
 dU2,high/ds=−(u/2)∫φ²|∇φ|²（exact Galerkin），∫||G||²ds=U4。
故
 |χ∞|≤sqrt(22 g² Kmax/u) sqrt(U2,high U4)≤0.422138 (U2,high+U4)（R5）。
这是真正物理梯度能量的界，不依赖极小 finite trig compactness constant。尾 anchor 至少保留约57.8% 正四次及高梯度能量，且不因加入 χ∞ 造成远场巨大负势；有助于 tail normalization 和真实 mgf 定价。本轮 α、aF² 的实际数值仍未达到有用的小误差。
