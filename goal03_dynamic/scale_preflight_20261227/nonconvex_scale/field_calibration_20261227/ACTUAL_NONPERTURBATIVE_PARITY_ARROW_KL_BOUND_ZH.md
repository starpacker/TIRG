# 原真实有限驱动的全电影 parity-screening KL 上界（无需弱展开）
本页从前轮真实 parity steady decomposition 继续，直接构造**path signed log-odds 的精确 J×asymmetry product**，并给原 A detector 全映画 KL 的 nonperturbative upper interface。不是 KL triangle、mean-only 或 Gaussian 参考替换。原 finite R actual b_±, ρ_±, g,H 不变；− 分支只是 R 共轭数学表示，无物理新采集。Gate D 仍未通过，实际尺度费用另付。

## 1. 真 path likelihood 对共同 even-reversible reference
令 R=spin sign×πx translation，原 A 读出 R-even。前轮定义 ρ_s=(ρ_++ρ_−)/2，d=(ρ_+−ρ_−)/(ρ_++ρ_−)，h_±=1±d，actual current v_±=b_±−∇logρ_±。此处 reference Q 为 true-even reversible diffusion b_s=∇logρ_s，stationary ρ_s（并非 Gaussian 或 actual dynamics 替换）。ρ_s smooth positive, Fisher finite；reference stationary 存在由前轮同一 Fokker–Planck lift/local uniqueness。真实两 stationary path laws P_± 与 Q 在任意固定 finite horizon 等价：smooth drift difference、same nondegenerate additive noise、positive initial density，局部 Girsanov 停时到 compact，nonexplosion 使 union 覆盖全路径，不需要误假定 global Novikov。

Stratonovich Girsanov log likelihood（D=1）：
 log L_± = log h_±(X0) + ½∫ δ_±∘dX −¼∫[2b_s·δ_±+||δ_±||²+2 div δ_±]dt,
 δ_±=b_±−b_s=∇log h_±+v_±.
因为 div(ρ_± v_±)=0，所有 mixed drift×current 与 div v terms 在 symmetric integrand 中 exact cancel。gradient line integral 给 endpoint difference。因此
 **L_±(X)=U_±(X) exp(A_±(X))**,
 A_±=½∫ v_±∘dX           (time-reversal odd),
 U_±=sqrt[h_±(X0)h_±(XT)] exp{−¼∫ [||v_±||²+K_±]dt} >0  (time-reversal even),
 K_±=2 L_s log h_±+||∇log h_±||² =4 L_s sqrt(h_±)/sqrt(h_±).
此处 L_s=Δ+b_s·∇。所有真实 density/score/current 都保留，无 weak expansion。R swaps U_±,A_±; Q reversible 且 R invariant。若需要, Stratonovich time reversal 以 symmetric Riemann sums 在等价路径 law 下定义。

## 2. 隐藏 parity 混合的精确 signed log-odds
令 P_mix=(P_++P_−)/2, 因原 A detector R-even，它与实际 P_+ 的完整 A movie law 完全相同；前后 reversal 亦同。用 Q 表示 mix forward 与 reverse densities：
 l=(U_+e^{A_+}+U_-e^{A_-})/2,
 l^Θ=(U_+e^{-A_+}+U_-e^{-A_-})/2.
令 M=(P_mix+ΘP_mix)/2 为真实 time-symmetric latent mixture，s_X=(l−l^Θ)/(l+l^Θ)。定义
 A_e=(A_++A_-)/2, A_o=(A_+−A_-)/2,
 D_U=½ log(U_+/U_-).
双曲恒等式给 **exact**
 s_X = [tanh A_e + tanh D_U · tanh A_o]/[1+tanh D_U tanh A_e tanh A_o],
 atanh(s_X) = A_e + atanh(tanh D_U tanh A_o).
并且对 real a,b，
 |atanh(tanh a tanh b)|≤|a b|
（a,b≥0 时对 a 的导数 tanh b sech²a/(1−tanh²a tanh²b)≤tanh b≤b，再用奇偶）。故
 **|atanh s_X|≤|A_e|+|D_U A_o|**.
这里不存在仅因 p≠0 或 J≠0 单独就能让 A arrow 非零的假设。如果 p-only 物理 perturbation 仍 reversible，真实 v_±=0 ⇒ A_e=A_o=0 ⇒零；pure odd current family d=0,V_s=0，v_±=±V_a、U_+=U_- ⇒ A_e=D_U=0 ⇒零，任意强度、任意帧距。该 symmetry exact on full history，所以任何保 parity coarse-graining 后依然成立，不能由 pure J² 更慢就宣称其贡献 A 非零。

实际 all-g parity structure 进一步给明确 physical terms（ρ_s,V_s,V_a 定义见前轮）：
 A_e=½∫[(V_s−d V_a)/(1−d²)]∘dX,
 A_o=½∫[(V_a−d V_s)/(1−d²)]∘dX,
 V_s=P_sol^{ρ_s}(d b1).
D_U=½[atanh d(X0)+atanh d(XT)]−⅛∫(||v_+||²−||v_-||²+K_+−K_-)dt.
其中 K_+−K_-=4 L_s d/(1−d²)+4d||∇d||²/(1−d²)²，
||v_+||²−||v_-||²=[−4d(||V_s||²+||V_a||²)+4(1+d²)V_s·V_a]/(1−d²)².
因此 A_e 是真实 finite-drive mixed even current action，而 D_U 是实际 parity difference 的**time-symmetric likelihood**。D_U 不是 bare 坐标 λ，也不是仅 stationary covariance 的标量 p。它的乘积 A_o 是完整历史机制；需要真正 RG 可见投影，不能只用全场 d 的 norm。

## 3. 原 A full observed KL 的严格 upper
time reversal involution 给 D(P_mix||ΘP_mix)=D(ΘP_mix||P_mix)=2 E_M[s_X atanh s_X]。由于 |s|≤|atanh s|，
 **I_A ≤ 2 E_M[(|A_e|+|D_U A_o|)^2]**.
第一个 ≤ 来自实际原相机 data processing；它不需要对 reversible reference 使用 KL triangle，也不是弱信号 Taylor。若右边不 integrable，此 bound 只是 ∞，不会伪装成有限。实际全 path EPR 有限、但此具体 product upper 的 uniform 矩需要另证。
更准确地，令 observed movie symmetric measure M_Y，实际 signed posterior s_Y=E_M[s_X|Y]。固定 noisy detector，exact
 I_A=2E_(M_Y)[s_Y atanh s_Y].
由 tanh 在正半轴 concave，|atanh E[tanh Z|Y]|≤E[|Z||Y]，取 Z=A_e+atanh(tanh D_U tanh A_o)，得 conditional price
 **I_A ≤ 2 E_(M_Y)[(E_M[|A_e|+|D_U A_o| |Y])²]**.
这比简单全场上界至少不差，但为了真正 screen hidden UV，需要保留 s_Y 的 signed conditional expectation，而不一味 Cauchy/取 absolute。exact equation 为
 s_Y=E_M[tanh(A_e+atanh(tanh D_U tanh A_o))|Y].
可以与前轮 Gaussian detector weighted positive kernel/实际 bounded lower witness 配套，逐步构造 uniform finite-size KL upper；不得把本 identity 直接称为 actual scaling proof。若有效 scaling 下 actual visible even action 和 D_U 的相机可见乘积都 O(J_R p_R)，且 B 有 actual bounded witness Ω(J_R)，就有望证明所需 ratio；今尚未控制这些真实 projection/tails、other parity fields、actual τ 或 frozen .004。

## 4. 与已得有限尺度证明的关系
真实 A/B conditional current R3–6 均已证明非零，充分短帧距 I=Θ_R(h²)，但 finite R lower constants 与真实 uniform scales 无关。本页解释为何同一实际物理驱动可以形成 A 的 mixed path likelihood，即使 pure odd J family 完整不可见。它排除 pure coordinate/readout 假象，也排除数学 pure J-only axis 的整历史响应。实际 fixed-drive path law 是否仍由 Jp leading，需将 exact A_e,D_U 与 physical RG energy admixture、field calibration Schur complement 对应起来，正是剩余主问题。未新增任何物理实验或确认。

## 5. 保留 signed posterior：更强的条件 KL 价格（不必要求全场 Z small）
令 Z=atanh s_X=A_e+atanh(tanh D_U tanh A_o)，m_Y=E_M[tanh Z|Y], c_Y=E_M[|Z||Y]。Gaussian detector 不改变 sign-mixture posterior formula（实际上任意共同 measurement kernel 都成立）。前节已证 |atanh m_Y|≤c_Y；另对实 z 有 |z|/tanh|z|≤1+|z|（z≥0 側由 e^{2z}≥1+2z）。因此
 **2 E_{M_Y} m_Y² ≤ I_A ≤ 2 E_{M_Y}[m_Y²(1+c_Y)]**.
这把真正有号条件 projection 与 log-odds tail 的价格分开，允许大量隐藏路径 Z 很大，只要求实际相机 signed posterior 足够小。若一致 E c_Y²=O(1), ||m_Y||₄=O(Jp)，即给 full observed upper O(J²p²)，无需 full path action small/DQM；下界可由 bounded detector witness 或同一 L²。若 uniform tail 不成立仍须真正付款。此不是从 finite R tail 自动获得的结论。

另可将已知 even reference 权重写成 exact two-source ratio。定义
 W=√(U_+U_−) cosh D_U cosh A_e cosh A_o, r=tanh A_e, t=tanh D_U tanh A_o.
则 actual M density=w(1+rt) relative Q，signed half density=w(r+t)。对 camera movie
 m_Y= E_{Q,W}[r+t |Y]/E_{Q,W}[1+rt |Y],
其中 Q,W 指以 W weight 的共同 even-base conditional expectation（可按有限 normalization 或 nonnegative kernel ratio 定义）。这明确了两个不同 signed physical inputs，pure odd axis 时二者皆0。不要用 absolute 大范数代替这两个真实 signed projections。

## 6. 另一等价 score-free latent action：只读原物理漂移及端点密度
若选原 even passive reversible μ∝exp(−U) 为共同 reference Q0（是真 passive，但不把它误作 active ρ），定义 H_±=ρ_±/μ, h_s=ρ_s/μ, ψ_s=½ log(H_+H_−), u=atanh d。真实 b_±=b0±B, δ_±=±B（本符号 B 含实际固定 g,H）。局部 Girsanov exact:
 L_± = H_±(X0) exp[±(A+E)−C0],
 A=½∫ B∘dX, E=−½∫(b0·B+div B)dt, C0=¼∫||B||²dt.
这里 A time-odd 而 E time-even；实际 quadratic active B divergence 0（H constant），故 E 是显式物理 drift contraction。实际 stationary endpoint H_± 未知，但**完全无需估计 score ∇logρ**。对 sign mixture,
 l=e^(−C0) h_s(X0)[cosh(E+A)+d0 sinh(E+A)],
 l^Θ=e^(−C0) h_s(XT)[cosh(E−A)+dT sinh(E−A)].
用 cosh identity 和 (operatorname{atanh} d=u)，严格得到
 **½ log(l/l^Θ) = ½[ψ_s(X0)−ψ_s(XT)] + atanh(tanh A' tanh E')**,
 A'=A+(u0−uT)/2, E'=E+(u0+uT)/2.
实际 endpoints 的 even density correction ψ_s 与 mixed action 分别显式。若 pure solenoidal odd B 对 μ 无散，H±=1,E=0, Z=0；若 pure gradient B，可逆 H±=e^{±χ}/Z±，A' exact0, ψ_s constant, Z=0。实际物理组合不能任意删除 endpoint even density contribution（可能给 nuisance cross）。该替代公式适于数学 reference bridge：若能用真实 stationary endpoint 密度比与物理 stochastic integrals 直接有号积分，则可在不回归未知 true score 情形下验证完整 nonperturbative fixed-gap movie numerator；在 R→∞ 仍需真实 normalized tails，不能以全场 passive RN variance 冒充已付款。无新增 physical samples。
