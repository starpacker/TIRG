# Agent3 原五帧传播余项交接：二变量 signed Peano filter 与 score 对偶试探

结合 Agent3 [3fecffa](https://github.com/starpacker/TIRG/commit/3fecffaab3ad62d1cbd11354814c4111b98dee69) 的真实曲率门槛，以及 [4336666](https://github.com/starpacker/TIRG/commit/4336666759234e5772e11da8b94cc2ae9e416bf5) 的 Witten skew Sylvester 恒等式。仅数学降阶，不改原 R3 相机、原驱动、h=.004 或门槛。后续并行分工：原五帧传播严格包围由 Agent3 专攻；实际 MH accept/reject 后验 defect 由另一条工作流处理；主线仍关注 fixed-drive critical high-shell，不重复竞争同一个昂贵控制 sweep。

## 1. 二变量滤波把全部时滞费用联合

在算子矩阵上令 X_g 左乘 W_g^*，Y_g 右乘 W_g；两者彼此交换。此前 S_g=(X_g+Y_g)K_g，K_g=(Y_g−X_g)Q_g。用 Agent3 的 Bω：
    Q_g Bω(W_g)−Bω(W_g)^* Q_g = k(X_g,Y_g) S_g,
    k(x,y)=[Bω(y)−Bω(x)]/(y²−x²),
    k(x,x)=Bω'(x)/(2x).
这是除法差作用在 K_g 上、再除 X_g+Y_g 的型恒等式；指数部分等同先前精确 Duhamel。真实被动谱上用谱型和 tails 证明延拓，不假定非自伴谱正交。

S₀=0，因此二阶系数只包括 k(X,Y) S₂ 与 k 对单次 −B₁^*（左乘）、−B₁（右乘）插入的导数作用在 S₁。对有限被动 Ritz block，导数由单参数三点 divided differences 精确计算。无需全 ν 或二次传播插入。梯度臂进一步可直接化为实际 scalar current，见 [337efad](https://github.com/starpacker/TIRG/commit/337efadb1d3ce4e2d1aeb10b01dbb9922ad1febe) 中 tirg_actual_A_scalar_current_direct；对于已有 Ritz Peano pipeline，此二变量式适合保留有号收益。

## 2. 严格近共振带内常数

ω=50,h=.004，x,y∈[30,70]：有 |k(x,y)|<.001065；任一单参 divided difference 在全部三个 rate 都位于该带时绝对值<.000125。推导：
    Bω''(λ)=2z³[a(1−z)+z], z=1−exp(−h(λ−ω)), a=4(.2+25/12).
|z|≤h exp(.08)|λ−50|，且 |a+(1−a)z|≤a+(a−1)(exp(.08)−1)，故 |B''|≤C|λ−50|³，C<1.597e−6。B'(50)=0，于是 |B'|≤C×20⁴/4。写
    k(x,y)=1/(x+y)∫₀¹ B'((1−t)x+ty)dt
并求一变量导数，得到 |k|≤max|B'|/60，|∂k|≤max|B''|/120+max|B'|/3600。
check.py 用正 Taylor +几何尾、准确有理数向上包络，非浮点拟合。

这些只是在谱元上的 bounds，不是全场 operator norm from entrywise magnitude；带内两频项可用于有限 HS 元。带外、混合及实际 Ritz truncation residual 必须分别真实定价。建议先输出三块有号贡献和 tail 价，严格检验原单侧 R≥−b, b<.9749。若 tails 主导，不再堆带内精度。参考模型四原时距均同号及共同 R≈−.0000471429 已独立复算，但都不能作为实际排零。

## 3. 目标型 score residual（若 S2 误差主导）

把所有有号 S2 reached tests 合成单一 area/curl 对 (a,c)，则 e=s−s_T 的配对误差是 μ(e H)，H=Re(V·P_sol a+c)。对任选 centered Poisson trial z，实际 A=−L0，r_s=δμ V−A s_T，
    μ(e H)=<r_s,z>_μ+<e,H−μH−A z>_μ.
首项可用已知实模型 polynomial residual/静态分部积分真实定价，尾项 ≤2.256||H−μH−Az||₂。不要把全局 score 误差与每个独立 time arm 的绝对权重重复相乘。必须保留真实 Hodge 投影残差，γ 仅可选试探。

尚无实际谱截断尾证书，未打开确认集，未宣称 Phase 03 重开或 Gate D PASS。
