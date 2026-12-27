# 非微扰两尺度：真实被动 Gibbs 谱隙与高条件 Poisson 双侧残差
2026-12-28 上海。独立共轭场 R3–5 实际已校准 r,u 参数。无新增物理采集，没有读取时间箭头/确认。以下被动 Gibbs 结果不是实际主动 generator 谱隙，不能改变原零场离散 MH 区间。

## 1. 严格非微扰实际被动谱隙：高模涨落恢复零模凸性

把零模 x 与全部非零 Fourier 模 y 分开，D=1 为工程扩散单位。实际被动势 U=Σ(K+r)|φ_k|²/2+u∫φ⁴/24−H x。固定 x 的真实条件高 Gibbs μ_H^x 强凸：
    Hess_yy U ≥ diag(K_k+r), η=min_{k≠0}(K_k+r)>0。
因 quartic Hessian 半正定。条件高态平移不变；非零模条件均值为零，实 cos/sin 对的 Hessian 平均为 K_k+r+u(x²+v)/2，v=E_μH||y||²。
Gibbs 分部 E[y_j ∂_j U]=D, E[(∂_j U)²]=D E∂²_j U，加 Cauchy 得非零实模 Cramér-Rao 下界。故
    v(x)≥v_*(t), t=x²,
    v_* = Σ_{k≠0} 1/[K_k+r+u(t+v_*)/2]。
这是实际条件高非高斯涨落的严格下界，而不是 Gaussian closure 近似。上界由条件 Brascamp–Lieb 得 v≤Σ(K+r)^-1。

低 marginal effective potential F(x)=−log∫e^-U dy，精确
    F''=E U_xx−Var(U_x)。
由条件 Brascamp–Lieb，Var(U_x)≤E (∇_y U_x)^T (Hess_yy U)^-1∇_y U_x。
又 ∇_y U_x 的 Fourier 系数为 (u/2)(φ²)_k。非零 k 下 E(φ²)_k=0（空间平移）；再次 BL，实正交 Fourier 坐标换回复坐标为 unitary，
    E|(φ²)_k|² ≤ 4 Σ_{q≠0} E|φ_{k−q}|²/(K_q+r)，
超出截断的 φ 为 0，零模项为 x²。由高模方差 BL 得
    Var(U_x) ≤ B0+B1 t，
    B1=u² Σ_{k≠0}(K_k+r)^−2，
    B0=u² Σ_{k,q,k−q≠0,均在实际 Fourier 球} [(K_k+r)(K_q+r)(K_{k−q}+r)]^−1。
因此实际低边缘
    F''(x) ≥ r−B0 + (u/2−B1) t + (u/2)v_*(t) = F_lower(t)。
隐式正根导数 v_*'≥−b/(1+b)，b=(u/2)Σ(K+r)^−2。在真实三个尺度，下函数导数 A−u b/[2(1+b)]>0，零点截距严格正，因此全球有效零模边缘强凸。恒定 H 不影响此曲率。这个结论比仅看 r<0 的裸势强得多（R5 的真实高模涨落恢复凸性）。

再用两尺度 variance decomposition。对任意适当 f，bar f=E(f|x)，
    |∂_x bar f|≤sqrt(E|∂_x f|²) + sqrt(B(x)/η) sqrt(E||∇_y f||²)。
由高条件 Poincare、低边缘带 F'' 权的 BL，
    Var(f) ≤ E[(a e_x²+2√(ab)e_x e_y+(η^-1+b)e_y²)],
    a=1/F_lower, b=(B0+B1 t)/(η F_lower)，e_x²=E|∂_x f|²,e_y²=E||∇_y f||²。
取实际二乘二矩阵的最大特征值上包即可得到全实际被动 generator gap：
    λ_p ≥ [sup_t λmax([[a,√ab],[√ab,η^-1+b]])]^-1。
程序把已声明 r,u 当精确有理数，k 冲量和三元组计数整数，所有 Σ 及正根二分、单调区间、尾 t≥128 线性下包、2×2 特征值行列式上包均用 Fraction 有理数并向外舍入。不依赖数值 Gibbs 积分或模拟。

| R | 低边缘 F''(0) 下包 | 进一步 x² 系数下包 | 新真被动工程 gap 下包 | 原凸包下包 | 改进 |
|---:|---:|---:|---:|---:|---:|
|3|2.724071|.343932|2.636144106782|1.55614|1.69×|
|4|2.058501|.303718|1.855045435551|.35823|5.18×|
|5|.996186|.042600|.756762654202|.002827675|267.6×|

物理尺度乘 κ^-2 后 gap 下包 R3 2.63614、R4 1.04346、R5 .272435。该证明对真实 finite-mode quartic Gibbs 非微扰、不是弱 u；它大幅解决上一轮全局被动 Poisson inverse 的最坏下包问题，但不证明实际主动 gap 或普适动态指数。进一步 R5 的 conditional η=7.0184 远比全局 .7568 强。

## 2. B 的纯主动系数：严格高条件残差预算，避免全局低慢模
在被动参考中 f,c 只依赖非零模 y，故 h_p=fL_p c-c L_p f 在**每个固定 x 的真实被动条件**均值严格零。若 trial ψ0 仅依赖 y（不能包含零模，即便真实 generator 系数依赖 x），则 R0=h_p−L_pψ0 亦条件均值零。对实际解 e0=L_p^-1 R0，Dirichlet 及高条件 Poincare 给
    ||e0||_H ≤ ||R0||/sqrt(η)；
不需要全局低 gap。

B 的一阶弱主动系数对任意保守梯度 perturbation 不变（若仅施该保守梯度，整条 Gibbs family 可逆，signed skew 恒零）。令 actual active V_g=β·∇，在均匀模减去其真条件均值 bbar(x)=E(β0|x)，即梯度 G=bbar(x)∂_x。K_B 对 Ṽ=V_g−G 不变。且真双侧源 F̃=Ṽ*1 条件中心：
    F_g=−div_μ β，
    F̃=F_g+bbar'(x)−bbar(x) U_x，
    bbar'(x)=−Cov(β0,U_x|x)（工程 D=1），
因为 active β0 不依赖均匀 x。可直接从条件 Fokker–Planck 积分验证 P F̃=0。任何 y-only trial χ̂ 的残差 Rχ=F̃−L_p χ̂ 也条件中心。
于是实际非微扰-u、弱 g 的 B 系数有双侧修正
    K_B=Eμ[r_g−χ̂ R0]−<L_p^-1 Rχ,R0>,
    |误差|≤ ||Rχ|| ||R0||/η。
这里上式最后一步使用两侧都在高条件中心空间，完全避开低慢模和全局 spectral gap；真实 coefficient 中低场与高条件主动均值的梯度已解析消掉。真实 r0/rχ 总体矩与 bbar 条件积分需认证。

数学 QMC 预检：对 x 固定网格 0–5，用实际条件高 Gibbs 密度、两个独立 512 Sobol 积分规则，计算 bbar、bbar'，对称 Hermite 插值（不是实际采样，也不是严格插值误差界）。高-only primal 基础为零模移除后的被动 Fourier 壳和低 polynomial；dual 为全非零中性对称 cubic 势的弱投影。实际有限尺度 passive QMC independent rule evaluate 512 nodes。R3/R4/R5 条件 dual RMS 从未经中心化的 ~4.06/~7.27/~13.3 降为 ~.5/~.9/~1.75；高残差乘积误差名义从上轮全局 R5 531–870 降为约 .56–.88。再用之前独立规则冻结的 zero-mean Lp 控制，B 三个 pair 两留出根符号均恢复 (-,-,+)；R3 nominal 6/6，R4 2/6，R5 0/6。全属相同已知密度数学积分代入，bbar spline、矩积分和真正 active/movie 传递未认证。实际 Gate D 未通过。
R5 专项进一步把 dual symmetric cubic 按真实 K≤45、45–90、90–Kmax 壳分开，独立训练规则直接最小化条件调整后的 Lp residual。两根 dual RMS 1.784→1.679、1.724→1.645；controlled B 点 (-.19970,-.23580,.33726)、(-.09174,-.16354,.20183)，名义 high product 误差 (.54087,.82682,.74106)、(.53344,.70173,.80854)，仍然不足。这个负结果强调只靠 cubic shell 不够，需真实高条件 Poisson 的更精确 local inverse（或显式 conditional score residual 的正负项），而不是继续压低全局 gap。
