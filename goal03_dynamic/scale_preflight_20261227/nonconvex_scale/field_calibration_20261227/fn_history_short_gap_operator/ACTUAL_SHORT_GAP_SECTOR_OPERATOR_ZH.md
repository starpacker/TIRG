# 真实有限尺度短帧距的 exact parity-sector 和物理 operator matching

**范围**：审计 parent `ACTUAL_SHARP_SHORT_GAP_KL_COEFFICIENT_ZH.md`，独立校准真实 finite R stationary continuous diffusion；原 A/B 五帧线性相机、原 Gaussian detector。h→0 是数学极限，不改原 .004，不新增物理样本，不声称 uniform R 或 Gate D PASS。

## 1. 精确系数审计

令真实 forward/reverse drift b,b†=b−2v，使用同一 X0~ρ 和同一个 Brownian W，边缘均非爆炸 stationary。底层 π=(X0,W) 固定，D_h=(Z_h^+−Z_h^-)/h 是两 latent means 的相差，噪声在共同耦合严格抵消。对于平稳 L² drift，先用 bounded continuous approximants（L²(ρ) dense）证明 b(X_t)→b(X0) in L²；尾部由 stationarity 统一控制，reverse 同理。于是 D_h→D0=(2 i C v(X0))_{i=0}^4 in L², Z_h^±→coalescent Z0。

在 joint experiment π与共同 covariance Gaussian kernels 的密度可直接计算 entropy= h² E||D_h||²_Γ5/2。Gaussian derivative shift 的 L1 continuity 和 uniform derivative norm C||D|| 证明 joint signed difference/h→Q0 S0 in L1（D_h L² implies L1, for fixed D0 dominated translation continuity）；无 path DQM。固定 y 的 posterior conditional numerator 对 π dominated convergence，denominator Gaussian mixture strictly positive；因此 bounded test 的 conditionals 收敛。Y-marginal L1 convergence 与 uniform bounded Taylor 支持 conditional variational expansion 中 varying centered test 的 joint signed derivative 极限。优化 bounded truncations of joint score S0，chain-rule conditional entropy 的 liminf 支付 exactly 1/2 hidden residual norm；与 marginal entropy variational lower 合并，实际 KL/h²→1/2 E(E[S0|Y])²。不存在直接 Taylor KL 的未证步骤，finite R 足够；只有 L² drift 尚不能声称 uniform R。

Coalescent detector Y_i=O+N_i, `barY=O+Nbar`, Cov Nbar=Γ/5, contrast RY=Σ(i−2)Y_i independent of barY and X0, cov=10Γ。Stationary projected current J_C=ρ_C E[Cv|O] divergence-free（true stationarity, smooth compact tests on O），Gaussian convolution derivative exactly kills `E[Cv·Γ^-1(barY−O)|barY]`（factor 5 irrelevant zero）。故 s(Y)=2 E[Cv|barY]ᵀΓ^-1 RY，KL coefficient 1/2·4·10=20。一般 n iid frames 得 n(n²−1)/6，n=5 gives 20。Parent formula 和真正 A jp coefficient 均正确，无 score factor 漏失。

## 2. B exact sector coefficients：真实物理 homotopy 全幅度

沿 parent 真 parity-current decomposition ρ_p=ρ_s(1+p d), v_{j,p}=j(pV_s+V_a)/(1+pd)，V_s R-even, V_a R-odd，div(ρ_s V_s)=div(ρ_s V_a)=0。复用真实 actual-derived homotopy argument，(j,p)=(1,1) 原真实物理；p,j 只是数学 multiplier，不等同 RG amplitudes。

B 观测 R_B flip 第三 complex channel，noise equivariant，与 reversal commute。
- V+ = (P+RΘP)/2，V−=(ΘP+RP)/2，couple underlying common sign mark. Mark+ 用 P 对 ΘP；mark− 用 RΘP 对 RP；后者 drift difference reversed R sign。Coalescent ρ_s observed base，signed current = (J−R J)/2=jρ_s V_a。两个 mark 的 joint Gaussian coupling 相同，故 §1 chain proof 逐字适用，得
[
 \lim_{h→0}K_V(B,j,p;h)/h²=20 j² E||a_B||²,quad
 a_B=Γ^{-1/2} E_{ρ_s}[C_B V_a|C_B X+N_{Γ/5}].
]
- W+ =(P+RP)/2，W−=(ΘP+RΘP)/2，同 mark 耦合两个顺／逆，current sum=j pρ_s V_s，得
[
 \lim K_W(B,j,p;h)/h²=20 j² p² E||s_B||²,quad
 s_B=Γ^{-1/2} E_{ρ_s}[C_B V_s|C_B X+N_{Γ/5}].
]
- K_U(h=0) 是 coalescent R-parity static KL，主要由 d_Y（以下）控制，与 j 不相关；不把其 h>0 值硬认 static energy。
- A R fixed，(a_A=0)，(d_A=0)，故 actual (\lim I_A(j,p;h)/h²=20 j²p² E||s_A||²)。完全非微扰 selection，真实 j,p multipliers 任意合法值，纯 J² 不可见。已证 finite R actual conditional nonzero，A mixed coeff 与 B V coeff positive（R3–6），范围仅 h→0。

### 真 B 总 KL 的更强 noncancellation identity

令 d_Y=E_{ρ_s}[d|barY]，barY distribution m_B=ρ_s,C*G_{Γ/5}，a=a_B,s=s_B。真实 observed conditional current (whitened) 为 j(a+p s)/(1+p d_Y)，barY law density (1+p d_Y)m_B。R_B symmetry gives d_Y odd, a(RY)=−R_B a(Y), s(RY)=R_B s(Y)（Γ commutes R_B）。R pairing 完全平方得：
[
 \frac1{20j²}\lim I_B(j,p;h)/h²
 =E_{m_B}[||a+p s||²/(1+p d_Y)]
 =E_{m_B}||a||²+p² E_{m_B}[||s−d_Y a||²/(1−p² d_Y²)].
]
第一项 strictly protected，asymmetric correction nonnegative，精确保留 signed negative feedback；不要求 d 小或分母 uniformly away0。在 |p|=1 finite R，true full drift L²、conditional Jensen 及 exact equality 证明该非负 integral finite；常数可能随 R 增长。与 B full group log-odds chain rule一致，且比单个 v lower 更明确。这是数学 same-budget sector normalization，未由定义把 mixed exponent当成已证。

## 3. True physical operator matching

对相机 C、真实 even mixture ρ_s，定义 noise-smoothed projection (\mathcal L_C V=Γ^{-1/2} E_{ρ_s}[CV|CX+N_{Γ/5}])。这是 fixed finite R Hilbert operator，其范数平方为 signed current density smoothed norm
[
 ||\mathcal L_C V||²=\int\frac{||Γ^{-1/2}(\mathscr J_C*G_{Γ/5})(y)||²}{(ρ_{s,C}*G_{Γ/5})(y)}dy.
]
Actual parity Hodge identity (V_s=P_{sol}^{ρ_s}(d b_1)), (V_a=P_{sol}^{ρ_s}[(1−d²)b_1+dV_s])。令
  T_A:d ↦ L_A P_sol^{ρ_s}(d b1),
  D_B:d ↦ E[d|C_B X+N_{Γ/5}],
  J_obs,R=||L_B V_a||.
(T_A) 对 d 线性（固定真正 ρ_s,b1），非全局小 d 假设。对任意 bounded vector detector test f，adjoint
[
 T_A^* f=b_1\cdot P_{sol}^{ρ_s}[C_A^T Γ^{-1/2} E(f(C_AX+N)|X)].
]
在 appropriate weighted domain 取闭包；此 field 是 R-odd scalar，真正匹配的是其相机 compatible odd component，而非所有 hidden d。实际 A mixed short response ratio
[
 p_{obs,R}=||T_A d||/J_{obs,R}
 =\sqrt{\lim_{h→0} I_A(R,h)/K_V(B,R,h)}
]
是操作型 gauge-invariant quantity，不自动等于 energy Wilson coefficient。若真实 critical normalization 给 (d=p_R e_R+d_⊥)（e_R 是 physical spin-energy admixture direction, projection normalized; gauge quotient 和 calibration 已另行处理），且
- `||T_A e_R||/J_obs,R` uniformly bounded above/below with nonzero constant;
- `||T_A d_⊥||=o(|p_R| J_obs,R)`,
- B correction integral /J_obs,R² bounded（或更强 O(p_R²)）,
则 exact short coefficients 给 (p_{obs,R}=Θ(|p_R|))。p_R∼R^−(ΔE−Δσ) 时，两个短 gap coefficient 的指数差为2(ΔE−Δσ)。这仍不是原 fixed .004 full movie；除独立 true time normalization 外，需要 uniform relative short-gap remainder 或真实 fixed macro time propagator estimate。

若想用 B coalescent parity data (D_Bd) 推断 (T_A d)，必须在实际许可 operator subspace 有 (ker D_B⊂\ker T_A)（稳定匹配还需定量 operator inequality）。若 hidden asymmetry 方向在 (D_B) 核里但在 A 作用非零，则不能只凭 B parity static proxy infer Jp。下面是具体反例。

## 4. B-invisible static d 却有 A true-form mixed current：精确 Gaussian operator fixture

只用 engineering Gaussian reference ν with (s_k=1/(9|k|²+m)), R=3 cutoff,m>0。A modes a=(1,0,0), b=(1,1,0), c=(1,2,0)，B 第三 mode=(2,1,0)。取
 `d0=Re(X_{−b} X_(0,1,0) X_a)`。
neutral cubic, R odd, 含独立对称 hidden mode (0,1,0)，故对 B full coalescent readout 和任意 independent detector `D_B d0=0` exactly。

取 A visible closure f=X_a X_c,h=X_-b²。四 mode charge sum zero, Gaussian covector
 W_sol=f∇h−η∇(fh), η=2λ_b/(λ_a+λ_c+2λ_b),
是 (P_{sol}^ν(f∇h))（normal-order no self contraction, δν W=0）。用 **raw physical quadratic b1** 而非 Gaussian solenoidal b1（后者替换单个 χ channel 会犯 cross-gradient cancellation 错误）：
 `(b1)_k=Σ_{q+l=k} (−9 q·l) X_q X_l`。
本目录独立符号 Wick contractions（18项）给
[
 \langle d_0 b_1,W_{sol}\rangle_ν
 =\frac{54(m+33)}{(m+9)^2(m+18)(m+45)(2m+45)}>0.
]
m=2.9078145815721927 时 .00026866203472636916（unit g coefficient）。另三个 neutral channels 也 B hidden且严格 nonzero，全列于 JSON，未挑掉负号：
 (-2,-2,0),(1,0,0),(1,2,0) +.00004742918680;
 (-1,-1,0),(-1,-1,0),(2,2,0) −.00006631314640;
 (-1,-1,0),(0,-1,0),(1,2,0) −.00002969806370.
闭合 complex pairing 的实部非零，因此 real visible field witness nonzero。若 T_A d0=0，Gaussian convolution injectivity implies visible projected current zero，则所有此类 visible polynomial pairing 都为0，矛盾。

d0 unbounded 可改为 (d_ε=\tanh(ε d0))，仍 R odd, |d|<1, hidden Gaussian sign symmetry 使 D_B dε=0；weighted dominated Gaussian moment gives ε^-1〈dε b1,Wsol〉→positive。故在自然 bounded parity field domain 上 kernel inclusion 真失败。**这是数学 operator matching no-go而非原真实 interacting stationary d 反例**：任意 dε 不一定由实际 b0±b1 的 stationary equations 实现。其价值是说明需真 stationary/RG constraints 对 admissible directions 做额外证明，不能从 B U static alone 推出 A mixed response。

## 5. Uniform remainder 的明确必要工作

有限 R exact coefficient 只用了 local continuity。若未来需实际 dimensionless short gap 缩放，用
 `ω_R(h)=sup_{s≤4h}(||C b(X_s)−C b(X0)||_2+||C b†(X'_s)−C b†(X'_0)||_2)`
控制 common coupling D_h−D0（i h integral，sum i² factors）。Gaussian derivative Taylor for bounded test 的 signed lower error 可由 ||D_h−D0||1 + E[||D0||||Z_h−Z0||] price；要与小 projected score 比，必须 relative o(signal)，不能用全场 common joint KL upper 代替 hidden conditional projection。Sharp upper chain-rule 还需 uniformly bounded/test truncation approximation of conditional hidden score 在真实 shrinking coefficient 尺度上有效。若 h_R 不趋0 的 fixed macro gap，则必须使用 actual semigroup/full movie projection，与短 h coefficient 无直接等同。

**判决**：真实 finite R exact B V/W coefficient 与总 KL protected current representation、物理 operator matching target、具体 B projection kernel counterexample均成立。A/B actual fixed physical continuous short h 可见 current nonzero，不表示 uniform critical p 或原 .004 通过。无采集，Gate D NOT PASS。
