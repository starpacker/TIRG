# 真实主动质量/场 score 的 leading tail 与中性物理能量复合秩
固定真实有限 R、actual continuous steady ρ±、原 u,g、相机与观察预算；仅数学上的小物理质量/场 perturb directions。前阶段已付真实 finite-R response s_U=∂ logρ_t/∂t 的 H¹ domain（进一步 polynomial-weighted 正则由协作给出），s_U solves (A+T)s_U=A U，U 是真实梯度 perturb potential；field U linear、mass U quadratic。以下给实际 nonGaussian score 的结构，不调用 passive/Gaussian 正性冒充 true active。无新数据。

## 1. actual mass/field score 远尾的严格 leading operator
令 q=s_U−U（U 可减常数）；−L†=A+T ⇒ (−L†)q=−T U，T=v·∇。
真实 stationary logtail logρ=−U4−U2+χ3+χ2+W, W globally Lipschitz。故 v=b−∇logρ=O_R(1+||X||²)，真实 reverse b†=−∇U4+O_R(1+||X||²)。对 |X|=t 大，Euler coercivity X·∇U4≥(u/6)t⁴。
 - physical mass: U degree2，|TU|≤C_R(1+t³)。取 V=C sqrt(1+t²)。真实 −L† V≥C c_R t³ outside sufficient ball；令 C dominate source。
 - physical field: U degree1，|TU|≤C_R(1+t²)。取 V=C log(1+t²)，真实 −L† V≥C c_R t² outside sufficient ball。
这两者来自原真 quartic radial drift；扩散 Hessian、lower drift absorbed。对 q−V−C0 的正部做 energy test：solution locally smooth、取 C0 足够大使其在内球为0；outside RHS −L†(q−V−C0)≤0。真实 L† 的 skew 部对正部平方积分精确消失，正部 Dirichlet energy≤0，故该正部恒0（在内球为0）。完整尾 cutoff 由 true weighted H¹ of score、polynomial v、barrier growth 与真实 quartic tail 支付。对 −q 同理。
于是严格 fixed-R
 **s_mass(X)=U_mass(X)+O_R(1+||X||)**,
 **s_field(X)=U_field(X)+O_R(1+log(1+||X||))**.
这是真 stationary **physical** mass/field insertion 的远尾主导次数，不是被动约定，也不是将 s_U=U 当作全场真实值。

## 2. Actual parity-symmetric physical neutral score
对 mass perturb k（nonzero Fourier harmonic）采用 partner-consistent field compensation（+/- 状态的 field 方向随物理 R 共轭），s_s=[(1+d)s_++(1−d)s_-]/2 是实际 even reference response。两 partner 的 quadratic mass potential 相同，linear field compensation O_R(t)，所以 s_s^cal=U_mass,k+O_R(1+t)。neutralize charged response by conjugate physical spin:
 P_k=Re[X_{−k} s_s^cal(k)] = Re[X_{−k} U_mass,k]+O_R(1+t²).
真实 field nuisance 的对应 X_{−k}s_field,k 只为 degree2+subleading log，任意有限 fixed calibration 系数不能消掉 cubic leading polynomial。对于此前原 A 四条实际隐藏中介 triads 的三个 probe incidence（rank3），任何非零系数组合 leading cubic 非零时，在某个 full-field direction 沿 t→∞ 有真实 P combination t³ c+O(t²) with c≠0。真实 positive smooth ρ_s 覆盖全部有限场，故这些 centered **actual active full-state** composites 的 L² Gram 严格非退化；不是之前只针对 passive measure 的 rank。具体 min eigenvalue 仍需可用真实 density/score bound，不能把 full-state rank 当作 camera projected overlap。

## 3. Physical mass response 仍必须保留真 d' 项
真实 measured local mass→spin compensated cross response 由
 ∂Eρs[d X_{−k}]=Eρs[X_{−k}(d s_s+d')],
 d'=(1−d²)(s_+−s_-)/2.
两 partner same quadratic mass leading cancel in s_+−s_-，因此 d'=O_R(1+t)（还带实际 saturation factor 1−d²），不是裸 energy insertion。沿 true χ3≠0 的 parity-saturated rays，d s_s X cubic dominates degree≤2 d'X；但这只排除全函数恒等抵消，并不认证总体期望、当前 A 的有号 projection、nor critical Wilson scaling。原 even-A current exact operator ⟨d,Va·W⊥⟩ 仍需 actual matching onto these physical score composites + hidden residual.真实 R-dependent constants、原 .004 lag 未解决，Gate D NOT PASS。

### 原 B 相机的实际 finite-R 局部物理重合与 detector 保留
协作的 B_SCORE_TAIL_REPORT_ZH 用实际 B 几何 a=(1,0,0), b=(1,1,0), c=(2,1,0)（与原第二模式共轭等价），在纯 e_c 的真实 quartic minimizer graph，exact mass tangent D_b M_a 为 1/√2 (R3) 或 1/(2√2) (R4–6)；真实 χ3 graph Hess_ab 已证非零。向 e=e_c+ε(e_a+e_b) 的真实 conditional tail 得 normalized actual dP_a/t³ 有非零极限，R3–6 符号 −,+,+,−；actual partner d'X 只有 t²，无法取消 leading tail。故对应由 d P_a 形成的 projected signed measure 在原**无噪** B 上非零，真实 detector independent Gaussian convolution 的 Fourier transform nowhere zero，注入性保证原 noisy B 的同一物理 overlap 也严格非零。不能将无噪 tail 的大 t 渐近直接穿过 Gaussian detector，且这不保证 whole-space signed average nonzero。A 的 symmetry 使 M_k∘minimizer=0，必须计算 next-order actual score correction 和 hidden shift；B local overlap 不是 I_B finite .004 或 physical Wilson exponent 的替代。
