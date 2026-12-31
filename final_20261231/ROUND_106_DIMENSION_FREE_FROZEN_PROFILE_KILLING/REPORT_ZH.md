# R106 — 无局域四阶矩假设的真实噪声时间平均质量：所有冻结长波 profile 一致

2026-12-31 最终冲刺 D-1。原零外场固定驱动、τ∈[-.234,0]、原 sharp Galerkin 截断与物理时钟。纯解析；0 新物理积分、0 确认集。R105 的 terminal score 需要加权局域四阶矩，本轮改从真实半群梯度的能量传播直接构造噪声注入。**对所有冻结长波 profile（不限空间 delocalization、维数可增长）给出一致的随机质量及标量 killed semigroup 缩小率**，是实际模型定理。完整随场自适应的向量 tangent 尚未通过。

## 1. 真实 adjoint 梯度的完整有号平方

与 R104 同一实际 Jacobian。改取 s=.15，G_s=I−sK，c_a=6a/s。乘积 band≤2，配方后不丢掉正平方：

    −<G_s u, (Db)^T u>
      ≥ τ||u||_G² +5.112 <G_s u,Ku>
         + (1/15)||Xu||² + (s/6)||u∇X−c_a ∇G_s u||².

这里 9−6a²/s=5.112，(1−4s)/6=1/15。另 ∥∇G_s u∥²≤<G_s u,Ku>，故

    ||u∇X||² ≤ 2||u∇X−c_a∇G_su||² +2 c_a² <G_su,Ku>.

联合能量中支付该项的系数 max{2/(s/6),2 c_a²/5.112}=80。

固定任意初态 x 及归一冻结空间 profile v，物理频带≤.5。取内球 B 半径 .5 的完整实 Fourier 基 e_j；a_j=v e_j 位于原实际保留空间，M=Σ||a_j||²=N_B，且 Σ||∇a_j||²≤M。R≥60 时 n_B=N_B/V> .47（lattice cube 下界 4π/3(.5−√3/(2R))³）。F_j(X)=<X,a_j>。

对末时 T 定义 backward gradient u_j(s,X)=∇P_{T−s}F_j(X)。沿真实 X_s，

    du_j=−(Db)^T u_j ds + sqrt(2D) (∇_X u_j)dW.

这来自 backward 方程及空间梯度交换；有限 R 光滑局部化，真实多项式扩散矩和共同 metric 的梯度界允许极限。点态 ||u_j(s,X)||_G≤exp(.234(T−s))||a_j||_G。因而能量恒等式在最后 h=.005 窗内给

    ∫_{T-h}^T Σ E_x[
       5.112 <G_s u_j,Ku_j>+(1/15)||X_s u_j||²
       +(s/6)||u_j∇X_s−c_a∇G_su_j||²] ds
       ≤ A_h M,
    A_h=(1+.468 h exp(.468h))/2.

推论：∫Σ E||X_s u_j||²≤15 A_h M，∫Σ E||u_j∇X_s||²≤80 A_h M。注意仅用实际 jointly evolving X 和梯度能量，没有把高场条件分离，也没有 X⁴v² 或 v 的空间 sup 假设。

## 2. 直接双线性重叠避免局域四阶 score

设 A(s)=Σ E_x<a_j,u_j(s,X_s)>，末端 A(T)=M。真实 Db 的线性、三次、主动三项分别给

    |A(s)−M|/M ≤
       9.234 h exp(.234h)/sqrt(.85)
       +(1/6) sqrt(15 A_h ∫_{T-h}^T E_x||X_t v||²dt)
       +2a sqrt(80 A_h h).

第二项只需要二次 potential：<X²a_j,u_j>=<Xa_j,Xu_j>，Σ||Xa_j||²=N_B||Xv||²；主动项用上节强制平方与 Σ||∇a_j||²≤M。此即突破 R105 的加权四阶障碍之处。

若最后 h 窗的积分 ≤.02，上式严格 <.4，故 A(s)>.6 M (∀ s∈[T−h,T])。真实 conditional martingale 方差恒等式于是给

    E_x ||X_T v||² ≥ Σ Var_x(F_j(X_T))
       ≥ 2D ∫_{T-h}^T Σ E_x||u_j(s,X_s)||²ds
       ≥ .72 h n_B.

对整个 H=2h=.01 窗，若 ∫_0^H E_x||X_t v||²dt≤.02，则 T∈[h,H] 的末 h 窗均满足条件；否则整窗积分自身>.02。两分支均推出统一、实际初态无关下界

    E_x ∫_0^H ||X_t v||²dt ≥ .72 h² n_B > 8.4×10^−6.

这对任意冻结 profile v（即便高度局域、可依赖完整 X0 后被冻结）成立，完全消除 R104 固定 d 损失和 R105 局域加权四阶假设。它是**真正物理时间内的局域 thermal killing**，不是点时 Gibbs 估计。

## 3. 从期望到统一概率，再到实际 killed semigroup

R104 共同 metric 给实际转移分布的 conditional LSI，不需稳态 μ 已知 LSI。扩散熵恒等式与梯度 Jensen 得

    Ent_{P_t(x,·)} f² ≤ 2D C_t E_x||∇f(X_t)||²,
    C_t=(8/3)(exp(.468t)−1)/.468.

故对线性 F=<X,a>，条件中心四阶矩 ≤16(D C_t ||a||²)^2（标准由 Lipschitz Herbst 尾积分；也可由上述熵微分直接复算）。在 H=.01 有 C_H<.027。

对 F_j 上述内球或对 product Xv 的完整 Fourier 观测基，分别令 M=N_B 或 N；后者用 a_j=P(v e_j)，在完整 product basis 内 Σ||a_j||²=N，因为 tr(P v² P)=N||v||²。若 Y_t=Σ F_j(X_t)^2，中心第四矩 Cauchy 与 (u+w)^4≤8(u^4+w^4) 给

    sqrt(E_x Y_t²) ≤ sqrt(8) E_x Y_t + sqrt(128) D C_H M.

对 Q=∫_{t1}^{t2}Y_t dt，Minkowski 同样

    sqrt(E_x Q²) ≤ sqrt(8) E_x Q + sqrt(128)(t2−t1) D C_H M.

分两种真实初态：

- 若 E_x A>.02，其中 A=∫_0^H||X_t v||²dt，使用完整 product 基，n≤4.4，sqrt(E A²)/E A <3.51，Paley–Zygmund 给 Pr_x(A>.01)>.02。
- 若 E_x A≤.02，针对内球观测 Q=∫_h^H ΣF_j(X_t)^2dt≤A，由上节 Σ Var ≥.72 h n_B 得 E Q≥.72 h² n_B，故 sqrt(E Q²)/E Q ≤sqrt8+sqrt128 C_H/(.72h)<88。Paley–Zygmund 给 Pr(Q≥E Q/2)>3.2×10^−5，且 E Q/2>.72 h²*.47/2>4×10^−6。

统一实际结论（保守常数）：

    Pr_x[∫_0^.01 ||X_t v||²dt ≥4×10^−6] > 3×10^−5.

任意真实起点、R≥60、任意归一 β≤.5 冻结 v。允许 v 依赖起点再冻结。对 λ>0 定义实际标量 Feynman–Kac 核 K_t^v f(x)=E_x[exp(−λ∫_0^t||X_s v||²ds) f(X_t)]，则

    ||K_H^v||_{∞→∞} ≤ q_λ=1−3e−5(1−exp(−4e−6 λ))<1.

按 Markov 性对同一冻结 v 迭代。真稳态 μ 保持原扩散，K≤P 的正性给 ||K_H^v||_{1→1}≤1；插值推出 ||K_{mH}^v||_{2→2}≤q_λ^{m/2}，其余时间 L² 收缩。此为**任意冻结长波 profile 的一致标量 killed semigroup gap**，真正从原动力学和热噪声导出，不再要求 v 的空间 sup 或固定模式数。常数很保守，不能据此支付最深负裸质量。

## 4. 剩余唯一核心

上式冻结 v；真正完整 tangent u=∇P_t q 或低模式梯度会依赖当前全场并旋转。不能用任意固定 v 的 scalar gap 直接代替矩阵随场适应的 Schur complement gap（旋转可导致 cross cancellation）。需要将上述短时 actual conditional local noise excitation 嵌入 lifted tangent 或 vector killed generator，控制动态 profile 旋转的耗散代价；并将严格常数提升到实际 τ 范围所需。现已从 R105 局域四阶矩路线绕过到真实二次、实际噪声下界，仍未闭合矩阵耦合或真临界性。Gate D INCONCLUSIVE；无 Phase04 重开。
