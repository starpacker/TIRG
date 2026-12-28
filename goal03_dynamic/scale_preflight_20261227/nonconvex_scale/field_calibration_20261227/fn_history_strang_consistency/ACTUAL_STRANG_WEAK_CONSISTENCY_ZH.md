# Actual R3 FieldStrang 弱一致性与统一离散矩

范围：独立校准的连续三维 Galerkin，R3；仅数学推导及标量符号 fixture，无新增物理轨迹、确认或 MH/连续协议混用。不宣称原 .004 KL 或 Gate D 通过。

## 1. 实际一步

在真实正交 Fourier 坐标，Q=K+m，A=exp(-hQ)，β=(I-A)/(2Q)，D(x)=(m-r)x-u P(x³)/6+He0，B=-Qx+D(x)。被动随机梯形 y=Ax+β[D(x)+D(y)]+ζ，其中 ζ~N(0,Q^{-1}(I-A²))。主动半步是显式 midpoint，使用 a_h=a/[1+h²(1+Z)²]，Z=||x||²；不是未经驯化的显式更新。

令 Δ=y-x。展开 Δ=(A-I)x+2βD+ζ+βD'Δ+βD''[Δ²]/2+βD'''[Δ³]/6。真实加性扩散发生器 L_P=B·∇+Δ_state。至 h² 的矩为

* EΔ=hB+(h²/2)[(D'-Q)B+Δ_state D]+O(h³)；
* EΔ_iΔ_j=2hδij+h²[B_iB_j+∂jB_i+∂iB_j]+O(h³)；
* EΔ_iΔ_jΔ_k=2h²(B_iδjk+B_jδik+B_kδij)+O(h³)；
* EΔ_iΔ_jΔ_kΔ_l=4h²(δijδkl+δikδjl+δilδjk)+O(h³)。

于是 P_h^P f=f+hL_P f+h²L_P²f/2+O(h³)。严谨余项路线：取 signed ε=√h，ζ=ε√2 analytic factor·ξ，β、A 为 ε² 的解析函数，U_h(y)=y−βD(y) 在 β^-1 度量下强单调，隐式逆导数一致有界。||Δ||≤C[h(1+||x||³)+||ζ||]；隐式微分至 ε6 得 (x,ξ) 多项式控制。对 C^6 且导数多项式增长的 f，Taylor ε5 + ε6 余项，Gaussian 对称消去奇项。真 P_h 则 Dynkin 三次积分，L³f 最高6阶。局部弱误差 h³ 乘以有限多项式权重。主动 a_h−a=O(h²)（带多项式权），midpoint 半步 =I+h L_A/2+h²L_A²/8+O(h³)。Strang 组合保留正确非交换交叉项，Q_h=I+hL+h²L²/2+O(h³)，弱阶2。

非弱阶3：附 exact rational scalar fixture，D=dx,Q=q，均值 h³ 差 d(q−d)(2q−d)/12 ·x，噪声方差 h³ 差 −d(2q−d)/6。实际求解残差 tol=max(h⁴,1e−12)，β 度量 α=1−βmax(m−r)，||yapprox−yexact||≤sqrt(βmax/βmin) tol/α。真实 R3 h=.004 上包2.777535e−10、.002 上包1.667575e−11；两步均 tol=h⁴。在严格 h→0 定理必须同步 tol→0，固定 floor 不允许无限外推。此为 exact arithmetic residual criterion 的位置误差费，不包含浮点 FFT/solver 错误或后主动 map 导数费。代码如达到 max iterations/报错也须另审，不能默认 tol。

## 2. 精确被动 virial 与完整离散 Lyapunov（独立复核 root 证明）

定义 U_h=x−βD(x)，V_h=Ax+βD(x)，M=[β(I+A)]^-1。直接差平方

||U_h(x)||_M²−||V_h(x)||_M²=2〈x,Qx−D(x)〉；
E||ζ||_M²=2N。

被动 exact step U_h(y)=V_h(x)+ζ，因此被动离散正常态若有二阶以上矩，其 E〈x,∇U_passive〉=N **精确**，不需连续稳态代替。

W=1+h||U_h||_M²。hM≈I、β≈h 在固定 R、小 h 一致。径向 〈β^-1 U_h(x),x〉≥c Z/h+(u/6)Z²−|H|√Z，故 ||U_h||≥c√Z+c h Z^(3/2)−Ch；多项式上包给 W≈(1+Z)(1+h Z)²，||∇W||≤C(1+√Z)(1+h Z)²。所有常数可依固定 R 和参数，不声称 R 一致。

实际主动全/半/中点位移受 Ch(1+Z)/[1+h²(1+Z)²]≤C 约束；中点的 1+Z 与起点可比，沿位移线段亦然。注意正确 denominator，(1+hZ)²/[1+h²(1+Z)²]≤2，因而 |Δ_A W|≤Ch(1+Z)^(3/2)，相对 W 的变化 ≤C√h；|Δ_A W^p|≤C_p h(1+Z)^(3/2)W^(p−1)。

被动 pre W_pre=1+h||V_h||_M²=W−2h〈x,∇U_passive〉≥1。紧集外径向内积≥cZ²；p 整数≥1，W^p−W_pre^p≥(W−W_pre)W^(p−1) 当 W_pre≤W。scaled Gaussian sqrt(h)M^1/2 ζ~N(0,2hI)，非中心偶矩展开给 E(1+||v+ξ||²)^p≤(1+||v||²)^p+C_p h(1+||v||²)^(p−1)。被动 inverse coercivity 及 t+h t³ 单调性给 ||y||≤C(1+||x||+||ζ||)，W(y)≤CW(x)(1+||ζ||)^6。后主动增量故期望≤C_p h(1+Z_x)^(3/2)W^(p−1)，前主动同理；对大 Z 由被动 −c h Z² W^(p−1) 吸收（有界位移保证起点/前主动大 Z 可比）。紧集内 W 一致有界，所有增量期望 O(h)。因此整步

Q_h W^p ≤ W^p + h C_p − h c_p Z² W^(p−1)

对充分小 h 一致成立。若实际隐式残差确定性范数≤tol≤h⁴，U_h(y)−[V_h(x)+ζ]=e，则 scaled e≤Ctol；矩费≤Ctol E(W_noise^(p−1/2)+1) ≤C h(1+Z)^(3/2)W^(p−1)，亦可吸收。固定 residual floor 对任意小 h 必须另处理或同步更改。

精确逆 diffeomorphism；近似迭代若其 y 仅依赖 preimage target，可借 Gaussian convolution 得 Feller；若算法另依旧 x 初猜且有 discontinuous stop map，则不能直接以卷积推出 Feller，需单独论证（上面矩不等式不依赖这一点）。精确核 occupation tightness 与 Feller 得不变测度；各高 p Lyapunov telescope + nonnegative moment truncation 给一致矩。任何已存在不变分布亦可用截断或 Harris/Foster 条件获取矩，勿凭未证存在/唯一性外推近似核。有限时 E W^p(X_n)≤E W^p(X0)+nhC_p 一致，无需离散全局收缩。

反例：实际零 Fourier mode，active=0，确定性 ζ=0 的三次隐式梯形，从 x→∞ 得 y/x→−1，微分 y'→−1，故不可能全局 Lipschitz factor<1。小 Gaussian ζ 邻域亦保持逼近 −1。这不违背连续同步收缩，也不违背此离散 Lyapunov。

## 3. 连续 R3 收缩把局部弱阶传给长期测度（结构定理）

已有 exact rational weighted Bernstein C=38，真 Jacobian 单边 ≤−rI，故 flow J≤exp(−rt)。D²Φ_t=∫J_{t,s} D²b(X_s)[J_s,J_s] ds，D²b 增长一阶、D³b 常数。与 invariant 同步耦合给 ||X_s^x||_Lp≤C_p(1+||x||)，所有 p。对 k≤6，Faà di Bruno 变分式每 forcing 项≥2 个低阶 D^jΦ；Minkowski/Hölder 与积分 e^{-r(t−s)}e^{-2rs} 给 ||D^kΦ_t||_Lp≤C_kp(1+||x||)^d exp(−rt)。局部截断后用矩收敛；chain rule 给 D^k P_t f 相同衰减与多项式权。Gaussian detector 对任意 bounded movie test 卷积后各潜状态光滑、混合导数有界；固定四段真 flow 组合给条件初态函数光滑多项式权。

精确 weak telescope:
μ0 Q_h^n f−ρ f=μ0 P_{nh}f−ρ f+Σ_{j=0}^{n−1} μ0 Q_h^j (Q_h−P_h)P_{(n−1−j)h}f。
若 π_h 是矩受控的不变数值律，则 π_h f−ρ f=Σ_{k≥0} π_h (Q_h−P_h)P_{kh}(f−ρf)。局部 h³ × 衰减 e^{-rkh} × 一致多项式矩，故真长期 stationary weak bias=O(h³/(1−exp(−rh)))=O(h²)。有限时 burn 项是真连续收缩上包，不是数值收缩。数值生成五帧电影还要逐段替换四个 numerical transition kernels；原 physical frame gap 对齐 grid 时增加有限四段 O(h²) weak error，不能只付初态偏差。

**实际 Gate 尚未付价**：这里未给 flow k≤6 导数显式常数、local weak defect 常数、离散 Lyapunov 多项式矩常数、实际 bounded gate detector 高阶导数、浮点/求解器成功审计及有限 burn 联合费。现有 .004/.002 paired 结果不能直接当 strict Richardson enclosure；formal O(h²) 没有数值门槛意义。R4–6 未证明真全局收缩。本报告不是 actual typical KL 下/上界或 θ 结论。
