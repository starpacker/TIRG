# R109 — 实际完整 M1 在裸 τ=0 的 susceptibility 上界：χ ≤ C R^(3/2)√log R

2026-12-31 最终 D-1 冲刺。**首次将 R104–108 的真实随机质量、完整切向混合与实际指数矩结合，获得原模型一个完整参数点的无条件临界标度排除。** 本文 τ=0，F=0、a=.18√3 固定、原球形 sharp Galerkin 截断、物理 V=R³，R≥60。未改模型，不新增积分。结果排除通常 χ∼R^(2−η), η<1/2 的真实族在裸 τ=0 出现；不排除原深负 τ 窗口的临界点或所有弱发散，即 Gate D 仍未通过。

## 1. 从 R106 扩展到全保留 profile：可支付的 UV 方向漏损

R106 用任意冻结、带宽≤.5 的 v。本轮允许 v 为任意保留 profile，v_H=P_{|k_phys|>.5}v。固定起点 x，v 可依赖 x、之后冻结。取内球 B 半径 .5 的完整 Fourier 实基 e_j，a_j=P(v e_j)。实基可通过复 Modulation 基成对计算 trace：

    M_0=N_B||v||²,
    M_A=Σ||a_j||²≥N_B(||v||²−||v_H||²), M_A≤M_0,
    Σ||∇a_j||²≤M_A.

因为低分量乘内球波完全在原保留球内，且每个复 Fourier modulation 是频率平移。对 F_j(X)=<X,a_j>=<X v,e_j>，真实乘积 Cauchy

    Σ||X a_j||² ≤ 2N_B[||Xv||²+||X||∞²||v_H||²].

最后一式由 a_j=v e_j−(I−P)(v_H e_j) 及正交收缩（内球基 Σe_j²=N_B）。原球的平滑 Bernstein multiplier 给 ||X||∞²≤C V^(1/2) W(X)^(1/2)，W=U+C≥1 是 R108 势能。L W≤CW、凹函数 sqrt W 的 Ito 比较给 E_x sqrt W(X_t)≤C sqrt W(x) 对 0≤t≤.01，常数统一。

任取 0<h≤.005，H=2h。借 R106 原真实 backward gradients ∇P_{T-s}F_j 的联合能量预算（末窗长度 h），将 cubic overlap 中原先 N_B∫||Xv||² 替换为上面 2N_B 的预算。若

    ||v_H||²≤.1||v||²,
    I_x(v)=E_x∫_0^H||X_t v||²dt ≤.005||v||²,
    C h V^(1/2) sqrt W(x)||v_H||² ≤.005||v||²,

则最后 h 窗的 cubic overlap 预算 ≤.02 M_0，R106 同一算术给总 overlap 改变量 <.4 M_0。末端初值 M_A≥.9 M_0，故对 T∈[h,2h] 的整个末窗 A(s)>.5 M_0；条件方差恒等式和 Cauchy 得 E_x||X_Tv||²≥.5 D h M_0. 积分 T∈[h,2h] 给 I_x(v)≥.5 n_B h²||v||²，其中 R≥60 时 n_B>.47。若 I 自身>.005||v||²，该下界也成立（h≤.005）。若任一高尾条件失效，可由该条件直接给出使下界右侧非正的误差项。

总之严格存在与 R、x、v、h 无关的 c>0,C<∞：

    E_x∫_0^(2h)||X_t v||²dt
      ≥ c h²||v||² − C h²||v_H||²
         − C h³ V^(1/2) sqrt W(x)||v_H||².                         (1)

这是实际全空间 profile 可在起点依赖全场后冻结的热注入不等式；不要求 v delocalized、weighted local X^4、v 的固定维数。高模式漏损被显式保留，不能假装消失。

## 2. τ=0 真正全空间梯度半群的总耗散预算

q=<X,e0>，u_t(X)=∇P_t q(X)，G=I−.15K，e(t)=E_μ||u_t||_G²。真实 PDE ∂_t u=L u+(Db)^T u。R106 exact positive square 给在 **τ=0**：

    −e'(t) ≥ c E_μ[
       ||∇_r u||² + ||Xu||² + ||u∇X||² + D||∇_X u||_HS² ].

此处第一三项来自同一平方联合预算，c>0 统一。共同 metric 真 tangent 梯度界还给 **点态任意 x,t 均 ||u_t(x)||_G≤1**，不是期望估计。e(t) 单调不增；任意 t0,T，令 e0=e(t0)，则上述四项在 [t0,t0+T] 的总积分≤C e0。若 e0=0 后续均为零。

为连接真实同一路径上的 u，令 μ 为原稳态，U_s=u_{t0+T−s}(X_s), s∈[0,T]。则 U_s 为实际 backward gradient 扩散：

    dU_s=−Db(X_s)^T U_s ds+sqrt(2D)∇_X U_s dW_s.

因此均匀 ||U_s||≤C，E||U_s||²≤C e0，且所有上述正耗散总预算≤C e0。记 H_T=∫_(t0)^(t0+T) E||u_t||² dt=∫_0^T E||U_s||²ds。

## 3. 完整变化的 short-time 占据下界与上界

真实实际 drift transpose：

    Db^T U=−9KU−P X²U/6−2a P div(U∇X)            （τ=0）

其中 P div 的向量 L² 算子 norm≤1。用 Bernstein、真实 R108 W 指数矩，取截断 L≥1。||X²U||²≤||X||∞²||XU||²，W≤L 时 ≤C V^(1/2)√L||XU||²；尾上由点态 ||U||≤C 得 ||X²U||²≤C V W。于是

    ∫_0^T E||Db^T U_s||² ds
       ≤ C V^(1/2)√L e0 + C V T exp(−c L).                    (2)

同理高带 U_H=P_{|k|>.5}U 的 norm 由空间梯度控制，

    ∫ E||U_H||² ≤ C e0,
    ∫ E[√W ||U_H||²] ≤ C√L e0 + C T exp(−c L).              (3)

这些界没有把全局 W 直接当作局域 weighted moment；高场尾由实际指数矩和点态梯度范数截断支付。

令 H=2h<T。对每个 r∈[0,T−H] 使用 (1)，以真实 F_r 的条件起点 X_r 冻结 profile v=U_r（它是 X_r 的函数，未来未使用）。对 r 及初态求期望：

    J:=∫_0^(T−H) dr∫_0^H dt E||X_(r+t) U_r||²
     ≥ c h² (H_T−C H e0)
       −C h² e0 −C h³ V^(1/2) (√L e0 +T exp(−c L)).        (4)

另一方面，实际 profile 变化满足 Ito isometry 与 Cauchy：

    E||U_(r+t)−U_r||²
      ≤ 2t ∫_r^(r+t) E||Db^T U_s||²ds
          +4D∫_r^(r+t) E||∇_X U_s||²ds.

积分 r,t 时，任一 s 出现在长度≤t 的 r 区间，因此

    ∫dr∫dt E||ΔU||²
      ≤ C H³∫ E||Db^T U||² + C H² e0.

将 X_(r+t) multiplication 再以 W≤L 和指数尾分开（尾上 ||ΔU||≤C），得

    J ≤ 2H ∫ E||X_s U_s||²ds +2∫dr∫dt E||X_(r+t)ΔU||²
      ≤ C H e0
          +C V^(1/2)√L [ H³(V^(1/2)√L e0+V T exp(−cL))+H² e0 ]
          +C V^(1/2) T H exp(−c L).                        (5)

这里是真正随 X 演化的全空间 U_s，未假定其方向不旋转。取 L=A₀ log(e+V+T+1/e0)，A₀ 固定足够大使 V T exp(−cL)≤e0；h=(V L)^(-1/2)≤.005（R≥60）。(4),(5) 联合除 h²，使用 H=2h，得到

    H_T ≤ C sqrt[V log(e+V+T+1/e0)] e0.                     (6)

若 T≤2h 则直接由点态/均值 norm bound 有同一式。**这是 full tangent、任意方向混合的实际 finite-time integrated susceptibility 界**，避免了仅凭固定方向 Feynman-Kac gap 推出矩阵 gap 的错误。

## 4. 从有限时间严格延伸至全时窗，避免假设物理 z

记 e0=e(t0)>0，s0=log(e+V+1/e0)，选 T=A sqrt(V s0)，A 固定足够大。由单调 e(t) 和 (6)：

    e(t0+T) ≤ (1/T)∫e(t)dt ≤ H_T/T ≤ e0/2,

因为 log(e+V+T+1/e0)≤C(1+log A)s0 且 sqrt(1+log A)/A→0。逐次构造 t_j 和 e_j，e_j≤2^(-j)（初始 e(0)=1），时间长度正且总时间发散。每段积分≤C√V e_j √log(e+V+1/e_j)。函数 e↦e√log(e_const+V+1/e) 在 (0,1] 单调增，故全部段求和

    ∫_0^∞ E_μ||∇P_t q||²dt
      ≤ C√V Σ_{j≥0} 2^(-j)√log(e+V+2^j)
      ≤ C√[V log(e+V)].

有限 R 原扩散均匀椭圆、耗散四次约束、不可约且唯一不变密度，有实际 ergodic L² 方差恒等式（对 q 以矩界截断复核）：

    Var_μ q = 2D ∫_0^∞ E||∇P_t q||²dt.

于是原实际 τ=0 模型

    χ_R=V Var_μ q ≤ C R^(3/2)√log(e+R).

未用既知临界 z，也没有把点值瞬时恢复率当作有效 susceptibility。η<1/2 的预注册常见三维 interacting χ_R∼cR^(2−η) 在该裸参数点严格不可能。它只控制 χ，仍可允许较弱发散；不自动判定所有 ξ 定义。

## 5. 未完成的深负质量区

若 τ<0，则第 2 节耗散预算变为 C(e0+|τ|H_T)，且点态 gradient bound 增加 exp(|τ|t)；第 3 节不能原样吸收。故 (6) 的 full-vector dynamic rotation 处理仅在非正增长的共同 metric 情形闭合，对于原候选 τ≈−.234 并未排除。下一步是把真实随机质量修正提高并带入深负质量预算，或者证明足够小的实际切向增长率；不存在把裸 τ=0 的证明挪到 independently calibrated field/mass 路径的许可。

Gate D INCONCLUSIVE，Phase04 未启动；原 R3 的同盒严格 I_A<I_B 不升级为共同临界族。
