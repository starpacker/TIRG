# 原 B 相机真实 parity-time-even 与 odd-arrow sectors 的严格非零（R3–6）
继 PARITY_RESOLVED_OBSERVER_ARROW_EXACT 的同预算三 sector 判据，本页严格给出两个不同真实 B sectors 的 qualitative actual positivity。原 finite-drive continuous Galerkin、同一实际 fixed g,H、原 B 三复 Fourier modes/原 detector；R3–6，不新采样。不是 Gaussian；不确定 uniform scale 或 fixed .004 odd-arrow。

## 1. 从真实静态密度 tail 证明 B 的 u sector 实际可见
在 B cos visible 基 a=(1,0), b=(1,1), c=(2,1)（使用共轭等价原相机），R_B flips c，保留 a,b。上轮纯 cos c quartic ray 对所有 R3–6 有 G(e_c)=u e_c/4；3c 不在所用 Fourier 球。给 visible direction e，hidden quartic minimizer x̄(e) unique，真实 B marginal tail
 logρ_B(t e)=−t⁴ U4(x̄)+t³ χ3(x̄)+t² Φ2(e)+O(t).
P_R 真物理 symmetry R maps minimizer equivariantly; U4,Φ2 R-even（Φ2 =χ2−U2+½d_hH^-1d_h，其 cubic d parity odd, square even），χ3 R-odd。故只要 χ3(x̄(e)) 非零，就有 actual static B marginal R-odd asymmetry，而不是 Gaussian proxy。

在 pure e_c，J_a,J_b 为实际 hidden minimizer graph tangents；d=∇χ3, C=D²χ3, z0=H_hh^-1 d_h。有效 cubic marginal Hessian
 D²_(a,b)[χ3(x̄(e_c))]=J_aᵀ C J_b − z0·D²G_H[J_a,J_b],
第二项来自 (partial_{ab} y^*=-H_{hh}^{-1}D²G_H[J_a,J_b])，不能遗漏。用原已 exact 真实 transport cosine blocks/Sylvester（与 projected curl calculation 一致），新增 Hessian 逐个 exact rational/sqrt2:
| R | effective Hessian (unit g) |
|---|---:|
|3|27√2/10|
|4|−2151√2/70|
|5|−981√2/20|
|6|6093√2/68|
四者非零，因此 χ3∘x̄ not identically zero。选任一非零方向 e，logρ_B(t e)−logρ_B(t R_B e)=2t³χ3(x̄(e))+O(t) nonzero for sufficiently large t. 由紧集连续性，B marginal law≠R_B-transformed law。原独立 Gaussian detector convolution injective（Fourier factor strictly positive），所以 true single noisy B frame parity asymmetry 非零。

在任何 finite movie frame gap h（含原 h=.004），time-symmetric movie mixture 的单帧 marginal 仍为同一 stationary B. Hence **K_U(B,h)>0**，即 R-odd/time-even sector u_B 严格非零。此为实际物理静态 asymmetry，尚不是 Ising energy-overlap exponent p_R，也没给 uniform lower；Hessian 值在 R3–6 变化甚至 sign flip，不能作临界拟合。

## 2. 真 B 的 R-odd time-arrow sector v 也实际可见（sufficiently-short lag）
新 true log-tail global Lipschitz remainder W=logρ+U−χ3−χ2 直接简化前轮 conditional calculation：实际 v_phys=B2+H−∇χ3−∇χ2−∇W。Conditional X_H=t y*(e)+ξ, true ξ moments bounded and ξ→ξ0. 因 ||∇W||≤Lip_R，真实 **pointwise (uniform compact e away0)**
 c_B(t e)/t²→V2,L(e)=B2_L(x̄(e))−∂Lχ3(x̄(e)).
这里没有对未知 marginal log-tail O(t) 微分。V2,L R_B-odd，而之前 actual deterministic quartic transport curl certificate 在 R3–6 all nonzero (−9√2, −54√2/5, −54√2/5, −117√2/10, unit g)，故存在 e with V2≠0。

令真实 observed current measure (mathscr J(o)=ρ_B(o)c_B(o))，其 R-odd component
 (mathscr J_-(o)=[mathscr J(o)-R_B mathscr J(R_B o)]/2).
在该 e 的大 t，
 (mathscr J_-(te)/[ρ_B(te)+ρ_B(tR_B e)] = t² V2,L(e)/2+o(t²)
e0).
density 两项均正，leading 不可能因为实际 static asymmetry 的不同权重互相抵消。故是真 R-odd projected current measure strictly nonzero，而不只全条件平均 c_B 非零。
Gaussian detector injectivity + 前轮 exact first temporal contrast of bounded reversal-odd characteristic 给一个 R-odd test with nonzero derivative（把任意 detector test 做 R-odd projection 即可隔离 (mathscr J_-)）。因此 **true B sector K_V(h)=Θ_R(h²)** for sufficiently short h. Lower 由 Pinsker 及 nonzero weak derivative；upper K_V≤I_B 由同一电影 mixtures 的 KL joint convexity，且真 stationary forward/reverse synchronous coupling gives I_B=O_R(h²)。该结论和 previous total B short order 一致，但现在明确 **odd×odd J-like sector**，不是 accidentally parity-even arrow causing all B signal。
原固定 .004 的 K_V actual sign 仍无统一定量证书；本页不从 h→0 极限跨越 finite gap。

## 3. 同预算三 sector 对 critical 目标的实际价值
在真 B 相机 R3–6 已证明 actual static parity u sector 非零（任意 h），以及 odd-arrow v sector 非零（足够短 h）。与 A/B both I=Θ_R(h²) 结合，首次在实际 3D model 而非 Gaussian 对照中分开 physical asymmetry 与 odd-arrow。它们为 Jp physical matching 提供必要但不充分条件：仍须证明 u sector 对 Ising energy admixture 的 leading projection、v sector 对真正 J RG mode 的 projection、actual even w_A 为 mixed leading 且 coefficient 不消失。不能从 tail 非零或有限 R 数值符号得到统一 θ。

复算 physical_B_static_parity_tail.py / PHYSICAL_B_STATIC_PARITY_TAIL.json。原 χ3 gradient/Hess physical transport exact，不读取/重购 trajectory。
