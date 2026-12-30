# 夜间并行轮 28：真实 quartic 空间平均全阶矩；当前隐态 Poisson 反馈；原相机 Markov／memory 的无作弊分解

**Gate D OPEN。** 原固定驱动零外场与相机完全不变；0 新 physical integrations。本轮支付原实际全场和任意 clamped 低背景的总体高阶矩债务（注意不等于单点全高阶矩），从而对真实 high force Poisson solution 得到 uniform 带权 transport，并将反馈直接化为实际 low current work，无需先证明实际低参数 relative score 的二阶 transfer。另给出真实 mode-history 的 Markov-current 与 memory 分离。

## 1. 原实际全场 Q=∫X⁴ 的所有固定阶概率矩一致有界

原 Fourier Galerkin X，τ≥−.234，a²=.0972，V=R³，n=N/V 有界。写 Q=∫X⁴, Z=||X||₂², A=∫X²|DX|², P3=||P X³||₂², B=P|DX|², W=∫|DX|⁴。原带限恒等不等式 W≤9A（ROUND12，更强的 −5G²/9 可舍），P3≥Q²/Z≥Q^(3/2)，因为 <X,P X³>=Q。原实际 full generator 对 Q：
  L Q=4[-27A−τQ−P3/18+a<PX³,B>]+12 n Z.
Cauchy 与 Young（ε=1/36）:
  |a<PX³,B>| ≤ P3/36+9a² W ≤ P3/36+81a² A.
81 a²=7.8732<27。所以保留严格负投影立方项
  LQ ≤ −P3/9 −4(27−81a²)A+C(1+Q)
     ≤ −Q^(3/2)/9+C(1+Q).
这是**真正的 projector-tolerant pointwise Lyapunov**，不把 cubic sharp projection 当作 local drift。原 ∇Q=4P X³，Γ(Q)=16P3/V。对整数 p≥2，
  LQ^p = p Q^(p−1)LQ +16p(p−1)Q^(p−2) P3/V.
当 Q≥288(p−1)/V，后一项被保留的负 P3 至少一半吸收；对更小 Q，
  P3 ≤ ∫X⁶ ≤ ||X||∞² Q ≤ N Z Q ≤ C V Q^(3/2)
（最后是有限带空间 Fourier Cauchy；只在有限幅值区用，不假装 pointwise ground state 有 uniform sup）。V≥1 的情况取常数阈值即可。因此
  LQ^p≤−c_p Q^(p+1/2)+C_p(1+Q^p)
       ≤−c'_p Q^(p+1/2)+C'_p.
逐步以平滑截断 Lyapunov 作 stationary Itô，tail/nonexplosion 原 quartic radial 已证，得到 **sup_R Eμ Q^p<∞ for every fixed p**；p 非整数也由整数 Hölder。此结论强于 ROUND12 只需 E Q<59.38。它支付空间平均 Q 的 probability moments，不提供 E∫|X|^(4p) 或真实 critical normalized mode 的指数二次矩。

### 任意确定性 extensive 低背景 ell 的 clamped 高参考也满足多项式一致界

沿 ROUND26 low cube，H 原球补集；X=ell+y、ell 冻结，b_H=−9K y−τ y−P_H X³/18+a P_H |DX|²。Q 同样取 total X 的 quartic，P3_H=||P_H X³||²。扩散 term 12 n_H Z。与 full 方程唯一新增项来自 K ell 与 τ ell：
  L_H Q ≤ −P3_H/9−4(27−81a²)A
           +C(1+Q)+C Q^(3/4) Q_ell^(1/4), Q_ell=∫ell⁴.
这里 <X³,−9K y>=−27A+9<X³,K ell>，由于 ell 带限，通过物理波数上平滑 derivative multiplier 的 Bernstein ||K ell||₄≤C||ell||₄；不需要 sharp ball L4 projector。有 mass cross 同理。且
  <y,P_H X³>=∫(X−ell)X³ ≥ Q/2−(27/32)Q_ell.
当 Q≥C(1+Q_ell) 时此内积≥Q/4，||y||₂²≤Z≤sqrt Q，故 P3_H≥Q^(3/2)/16。Γ_H(Q)=16 P3_H/V，small Q 同样可用 P3_H/V≤C Q^(3/2)。保留 −P3_H/9 在 power calculation 中吸收噪声项，outside Q≥C_p(1+Q_ell) 得严格 −c_p Q^(p+1/2)，inside 的 positive drift 用 O(1+Q_ell^(p+1/2)) pay：
  L_H Q^p ≤ −c_p Q^(p+1/2)+C_p(1+Q_ell^(p+1/2)).
因此 **Eν_ell Q^p≤C_p(1+Q_ell^p)**（先从对应 higher p 或 Jensen）。low cube projector 的 L4 uniform 从 ROUND26；pointwise Q_ell≤C Q_actual；对真实 low marginal μ_L 积分，joint reference λ=μ_L ν_ell 同样具有所有固定阶 Q 概率矩一致有界。这是任意 extensive 低背景，不是只常数或 slow q。不同物理 protocol 的原数据没有混用。

## 1. 实际 clamped mismatch 的 Poisson current 转移（不先假设 actual low reference score）

仍用原 H high 共 metric κ_H，C_H<2.271。给实际 scalar force F_ell(y)=b_q(ell+y)，bar F_ell=Eν F；选真 clamped generator 的 mean-zero Poisson solution
  L_H^ell u_ell=F_ell−bar F_ell,
  u_ell(y)=−∫_0^∞ [P_t^ell F_ell(y)−bar F_ell]dt.
因原同噪声高 contraction 和下述带 weighted Lipschitz forcing，积分在有限 R 和任意固定 ell 收敛；解析 comparator 不运行新物理轨迹。

### Poisson solution 的实际梯度和参考 self-averaging 具 uniform bound

对 same-clamped complement 两初值 y,y' 耦合，差 L²≤C e^(−κ_H t)||y−y'||。沿 total fields 线段，由原 force derivative
  |F_ell(y_t)−F_ell(y'_t)|
  ≤ C ||y_t−y'_t||₂ [1+||X_t||₄²+||X'_t||₄²].
真实 high radial finite-time 能量（ROUND26）给
  d E||y_t||₂²/dt + c E Q_t ≤ C (1+Q_ell).
乘 e^(−κ_H t) 积分（正的终点和额外 κ∫norm² 可舍）：
  ∫_0^∞ e^(−κ_H t) E Q_t dt ≤ C(1+||y||₂²+Q_ell).
于是时间 Cauchy 得
  |u_ell(y)−u_ell(y')|
   ≤ C ||y−y'||₂ [1+||y||₂+||y'||₂+||ell||₄²].
特别 ∥∇_y u_ell∥≤C(1+||y||₂+||ell||₄²)，从真实和 reference moments 得 **Eρ||∇_y u||² + Eλ||∇_y u||²≤C**，真实高梯度不需要先证明 ρ 的 Poincare。参考 Poincare + Eν u=0 给 Eλ u²≤C/V。

对 actual conditional μ_ell 与 ν_ell 用 measurable optimal W₂ coupling π_ell，ROUND26 W₂²≤2C_H D_ell/V。上 weighted Lipschitz 显示
  Eρ u² ≤ C/V + C E_π [||y−y'||² M],
  M=1+||y||₂²+||y'||₂²+Q_ell .
由本轮 Q 全阶矩，E_π M^p≤C_p（marginals pay both）且 ||y−y'||²≤C M。按 M≤L 和 tail 分割：
  V Eρ u² ≤ C[1+ L bar D + V L^(−p)], bar D=Eμ_L D(μ_ell||ν_ell).
任取 γ>0，L=R^γ、固定 p>3/γ，得到严格
  **V Eρ u² ≤ C_γ (1+R^γ bar D)**.                            (B)
若使用 bounded global-Lipschitz F，直接 Lipschitz u 得同式无 R^γ loss；这里已对原未 clipped cubic force 支付，只需真实 bar D。若 bar D 本来 extensive，本式并非小量。零额外真实积分。

### 原实际 full current 定向提供每一分量的 feedback work

原 ρ current v=b−∇logρ/V。任意 bounded smooth low label f(q)，高分部积分
  Eρ f(q)(F_ell−bar F_ell)=Eρ f v_H·∇_H u.
真实 full div(ρ v)=0，对 f(q)u 联合分部（finite R smooth clamped parameter；若用作 uniform bound 只需实际下面两个 moment）：
  **E f(q)(F_ell−bar F_ell)
     =−E f v_L·∇_ell u − E f'(q) u v_q .**                   (C)
原 q 的一维 stationary marginal flux E[v_q|q]=0，故最后 u 可严格改为 u−E[u|q]。此式不需要 ROUND27 的 ∂_ell logν 在 actual ρ 下 Fisher transfer。它也与仅“clamped 高局部 law fast”不同：actual hidden mismatch 恰来自实际低 current 沿 Poisson susceptibility 的非平衡 work。

对真正 regular q candidate 采用 fixed bounded f_R(q)=f((q−m)/sqrt S)，χ=VS。记 Σ_L=V E||v_L||²，Σ_q=V Ev_q²，Q_u=E||∇_ell u||²，U_q=V E Var(u|q)（实际），则
  |E f_R(F−bar F)|/sqrt S
  ≤ ||f||∞ sqrt(Σ_L Q_u/χ) + ||f'||∞ sqrt(Σ_q U_q)/χ .       (D)
原实际 stationary F term=o√S。若 ROUND26 clamped restoring gap E f_R bar F≤−c√S，则必须至少一个：
  Σ_L Q_u≥c_1 χ  OR  Σ_q U_q≥c_2 χ² .
此是真实低 conditional current/Poisson susceptibility 二选；可对 L 的任意 Fourier 子块分别 Cauchy 得 sum sqrt(Σ_Li Q_ui)。上 (B) 支付 U_q≤Cγ(1+R^γ bar D)。所以在 polynomial χ、Σ_q=O(1)、bar D=O(χ) 的 hypothesized minimal-entropy branch，选 γ 小于 χ physical exponent 则 label derivative term=o(1)，实际 Ωχ work 必由低 current 及其 Poisson parameter sensitivity 供给。若 actual Q_u=O(1)，须 Σ_L≥cχ；若只 q 提供且 its EPR O(1)，必须 growing Poisson parameter sensitivity。真正 Σ_q/actual bar D/Q_u 仍未给出这个 upper，若 bar D extensive 可避开小量；不可据此宣布临界点不存在。下一重点是 ∂_ell u 的实际受控，而非一味提高旧 scalar drift lower floor。

作为导数工具：固定 ell 与 low direction e，∂_e bar F=Eν∂_e F−Eν<∂_e b_H,∇_y u>（微分 νL_H u=0）。且 Eν ∂_e u=−Eν u s_e，s_e 为 ROUND27 的真实参考参数 score，后者 Fisher≤C_H V Eν||∂_e b_H||²。因此 mean parameter derivative 的 1/√V 与 √V 精确抵消，不随盒尺寸爆炸；remaining centered/actual derivative 要用真正 propagation/coupling，不能把 reference mean 当作 whole Q_u。

## 2/3. 原 mode movie 的真实 Markov-current vs history-memory decomposition

数学解析 comparator：取原 full stationary X 的任何固定 real Fourier 子向量 U=P_U X（比如单一个复 mode、shared 两 mode、原完整 A/B），无探测器时其连续 latent 路径 
  dU_t = b_U(X_t)dt+sqrt(2/V)dW_U .
在自身 filtration F_t^U，innovation decomposition 的真实 predictable drift
  hat b_t^+=E_P[b_U(X_t)|F_t^U].
原 fully reversed process drift b^rev=−b+2∇logρ/V（平稳 diffusion；无奇变量时间反号，原相机 frame reversal），逆向 latent 自己的过滤 drift hat b_t^−=E_Q[b_U^rev(X_t)|F_t^U]，须在同一 canonical history 取值，不能直接把 hat b^+ 倒时。初始 marginal 相同，same covariance 2/V。有限 R Girsanov entropy exact（full forward/reverse 有真实有限 EPR，投影绝对连续；可用 stopped energy Föllmer drift equality）：
  D(P_{U,[0,T]}||Q_{U,[0,T]})
   = (V/4) E_P∫_0^T ||hat b_t^+−hat b_t^−||²dt .
原 five noisy frame detector 是此连续 latent 的固定采样+Gaussian channel，因此在 T=4h 原 physical lag 下 I_C≤此量。真实 forward vs backward filtering 是实际 time-arrow drift source；瞬时 Markov closure 不能取代它。

再取一个**可逆数学 low comparator** 
  dU_t = (1/V)∇log μ_U(U_t)dt+sqrt(2/V)dW ,
始于 actual marginal μ_U。其 law R_U 可逆，不需要称它为真实 coarse dynamics。令 g_U=E[b_U|U]，j_U^m=g_U−∇log μ_U/V。则 relative entropy identity、conditional orthogonality：
  D(P_U||R_U) = (V/4)∫_0^T [E||j_U^m||²
                               +E||hat b_t^+−g_U(U_t)||²]dt .   (E)
理由 E[hat b_t^+|U_t]=g_U；变量 history excess conditional mean0，交叉项恰0。memory term 按 past-window 长度单调不减（stationarity + nested conditioning），上限≤E Var(b_U|U)，而非未条件的整场 drift²。若需计算实际 continuous latent 全 entropy，这两项区分 static Markov current 与真正历史信息。这一 reversible reference 可在 smooth confining finite R 直接做局域比较，finite relative entropy 由 actual drift/score moments；不改变原采样协议。

### 原空间对称性给出单 mode current EXACT zero；shared 两 mode 只有径向 Markov current

- 单 complex Fourier pair U=(u_c,u_s)。空间平移在 U 上实现任意 phase rotation，空间 inversion 为 reflection。真实 conditional drift equivariant O(2)，所以 g_U(u)=γ(|u|)u，stationary density μ_U radial。故 marginal current radial；stationary ∇·(μ_U j)=0，加上 smooth origin/no flux at infinity ⇒ radial current 恒0（r μ_U j_r 为常数，origin 使0）。**任何单 mode path arrow 必来自 memory，绝非瞬时 Markov current**。单 q 一维同样。
- 原共有 a,b charge 的两 Fourier pairs，矩阵两行线性独立（det −1），空间平移实现 independent two phase rotations。g_U 每对可有 radial 与 tangential direction，系数依赖 r_a,r_b；共同 inversion 同时反射两 pair，切向系数变号但 radii 不变，故两个 tangential coefficients 都严格0。μ_U 只依 radii，marginal current 仅径向：**共享两 mode Markov arrow 若存在只能是两个 power/radius 的 probability circulation**（二维 radii 不自动零流），非 phase relation。仍可能另有 memory。
- 原每台额外第三 mode 使 charge linear relation，invariant phase exists（ROUND27 B triad、A quartet），此时不能套 independent U(1)^3 排除角 current。A extra pair-power 三类也保留真实 Markov 或 history 竞争，不能把全部 A4 标为 Jp。

把可逆 R_U 通过同一原采样/noise 得 R_C 亦 time reversible。真实 Hellinger 三角 H²(P_C,Q_C)≤4H²(P_C,R_C)≤2D(P_C||R_C)≤2D(P_U||R_U)。在已明确 ROUND22 true polynomial weak-readout regime (H²∼I_C/4) 下：
  I_C≤(8+o(1))D(P_U||R_U)
     ≤ (2+o(1)) V ∫ [E||j_U^m||²+E||hat b_t^+−g_U||²]dt.
因此实际 camera 任何 leading arrow 都必须由相应 static radial/phase currents 或 true hidden-history filtering cost 供给。单 mode j=0 时必占 memory；共有两 mode 可用径向坐标估计其 instantaneous contribution。不以 full EPR 的 extensive UV 背景冒充 singular exponent，不假设 path KL triangle。原 frozen five-frame cross-scale signed moment / same-family I_A<I_B / J² vs Jp 比值仍未闭合。

**结论**：本轮真实 quartic all-orders aggregate moment 是实际统一工具；Poisson low current 的精确 work equation 给出下一阶段更尖锐的实际必要上界。三关仍 OPEN，零新物理积分。