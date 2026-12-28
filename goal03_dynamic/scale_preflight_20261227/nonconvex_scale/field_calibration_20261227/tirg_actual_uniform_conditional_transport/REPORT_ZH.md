# 原 M1 真主动分布下，被动高条件 Stein transport 的 uniform 物理价格

这次解决上一份 active condition Stein identity 中一个实质欠费：被动 W_i 的 L²(ν_x) 不能直接代入 actual ρ_x。下面用强凸 Witten pointwise comparison + 真实全场四次矩给**实际 active ρ_s 下的有限相机方向 uniform bounds**。原 cutoff、物理参数、h=.004 不变；只是选择数学投影 low/high 切面。未证明完整低 conditional filter tangent 仍在有限相机 span。

## 1. 安全 high 投影选择与真实 full Q4

归一化 ψ=X/√R, V=R³, normalized physical K′=K/R²; retained 原球 Fourier |k|≤R。若 safe 条件 K′+r̃≥c>0 在某固定外半径 aR 之外成立，取 L 为 retained modes 且 |k_i|≤aR 各坐标，H=L complement。H 中每个 k 至少一坐标超过 aR，故仍 safe。L 包含所有非安全低模；即使 cube 的角超出球，因为输入 ψ 已带原 retained cutoff，P_L=矩形 Fourier projector applied to ψ。没有增加或删除真实模型 modes，也不要求壳层 eigenvalue 同一。

矩形 projection 在 L4 上有与 R 无关常数。简证：一维 real zero-mean f，periodic Hilbert transform Hf 的 analytic signal f+iHf 只有正频，平方也无零频，故其 real/imag L² 范数相同，推出 ∫f⁴+∫(Hf)⁴=6∫f²(Hf)²≤6√(∫f⁴∫(Hf)⁴)，从而 ||Hf||4≤(1+√2)||f||4。减均值和复部分拆只改变固定常数；正负半频 projector 由 1±iH 及零频常数组成。有限 interval projector 是两个 modulated halfline projectors 差，所以 uniform L4；三个坐标 Fubini successive projections 得 cube 的 uniform C4。因此
 Q4(x)=∫|P_L ψ|⁴≤C4⁴ Q4(ψ), x=ψ_L.
这一投影选择仅用于高 conditional proof；若原 high 分割不能改变（例如欲逐个冻结已预注册投影），不可直接把该常数用于 sharp spherical L4 projector。

原 physical active normalized drift 为 −∇U + g̃ P|∇′ψ|² (+ bounded uniform field, original H=0)，g̃ bounded（engineering g∝R^-1/2 与 φ=√Rψ 的换算）。带限 ∇′=R^-1∇_eng 在 L4 上 uniformly bounded：以 smooth compact cutoff χ(k/R)=1 on retained ball 扩展 multiplier i k/R，periodized Schwartz convolution kernel L1 bounded independent R via scale change。实际固定 finite UV 也保留 K′ 中常数 9。
写 Z=||ψ||²₂, Q4=||ψ||⁴₄，normalized torus volume 1, Z²≤Q4。真实主动平稳 radial Itô:
 (ũ/6) E Q4 ≤ N/V+|r̃| E Z + |g̃| E|∫ψ|∇′ψ|²| +|H̃| E|mean ψ|.
其中 |∫ψ|∇′ψ|²| ≤ ||ψ||₂ ||∇′ψ||₄² ≤ C Q4^{3/4}，|mean ψ|≤Q4^{1/4}。ũ>0 uniformly，其他系数 bounded，N/V=O(1)；Young/Jensen 吸收所有低次项，得 **E_{ρ±}Q4≤C uniformly**。以 cutoff finite-R true quartic tails 正当化 stationarity。故同样 E_{ρ_s}Q4(x)≤C，E_{ρ_s}Z≤C。对不同物理归一化或独立校准场尚未证 bounded 的 branch，此结论需重新代入真实 coefficients，不能混用；这里 original H=0。

## 2. 真 pointwise Witten transport

固定任意实际 low x、令 ν_x safe high Gibbs，L_H^ν=V^-1Δ_H−∇_H U·∇。对低向量 v（固定 x 可依赖 x）和 E_v=Σ v_i e_i，F_v=∂_v U。解 −L Φ_v=F_v−EνF_v, W_v=∇_HΦ_v。Witten equation:
 (-L+U_HH)W_v=U_HL v.
U_HH≥c，quartic Hessian nonnegative as full operator. 由 Schur complement， 
 (U_HL v)^T U_HH^-1 (U_HL v) ≤ (ũ/2) ∫ψ² E_v² ≤ (ũ/2)||E_v||∞² Z.
这里只用 quartic cross，high quadratic positive 加强；即使低 quadratic 非凸也无关。对 |W_v|² 用 product chain rule:
 −L |W|² =2W·U_HL v−2W·U_HH W−2V^-1|∇_H W|²
            ≤ −c |W|²+(ũ/2)||E_v||∞² Z.
故 
 **|W_v(x,y)|² ≤ (ũ/2)||E_v||∞² ∫₀∞ e^{-ct}E_y^ν Z(x,Y_t)dt.**
这里使用真正 clamped Poisson 且 pointwise in y，随后可对 actual ρ_x 任意取样，而不是将 ν variance 偷换为ρ。有限盒 W polynomial growth/semigroup derivative bound 与 strong convex conditional moments 使 endpoint e^-ct E|W(Y_t)|² 消失。

条件最小点 y_*(x) 满足 U(x,y*)≤U(x,0)；因 high quadratic ≥c, quartic≥0,
 ||y_*||²≤ũ Q4(x)/(12c).
高 conditional stationary drift强凸:
 E_y||Y_t−y_*||²≤e^{-2ct}||y−y_*||²+N_H/(Vc).
所以 ∫ e^-ct E Z dt ≤C[1+Z(x,y)+Q4(x)]，且常数不依赖 R, x, y（若 c fixed）。
结合：
 **|W_v(x,y)|² ≤C ||E_v||∞² [1+Z(x,y)+Q4(x)].**
该 estimate 对实际 ρ_x 不要求 Hess 或 density ratio。对任何固定有限 Fourier 相机向量 v，||E_v||∞²≤2d0||v||²。实际 full ρ_s 平均即
 **E_{ρ_s} |W_v|² ≤ C d0 ||v||².**
对 x-dependent v 则明确支付 E ||E_v||∞²(1+Z+Q4(x))；当 v=∇_x q 在所有低 modes 传播时，不能假设 d0 有限。数学 normalized ψ 与工程 camera X 的梯度 √R 因子必须按真实链式法则加回。

## 3. 对主动条件 score 的作用和剩余

上一份 exact transport Δ_i=G_i−W_i·G_H, ∂_i P_s g=E_ρ[∂_i g−W_i·∇_H g]+Covρ(g,Δ_i)。本定理确实支付 fixed finite low tested W_i 的**实际主动** L²，而不是只 passive conditional 或小 u。它不自动支付 E[W_i² G_H²]、reachability q 的全低 support 和 weighted norms、真实高 parity G_H 费用，亦不保证 actual active Q strong gap。若 bounded g directional ∇_H g 可用 actual energy 配对，固定 camera derivative 的第一 transport 项可由 Cauchy 直接价格；实际混合时间箭头 residual 仍需 signed low/full-propagation estimate，不能用这个 uniform W 值宣告 Jp 缩放。

进一步，ν_x 的被动 transport 满足 ∂_iν_x=div_H(ν_x W_i)。令 ℓ(x,y)=log(ρ_x/ν_x)，D_i=∂_i−W_i·∇_H。真实边缘 log ratio h_L=log(ρ_s,L/μ_L) 则 E_ρ Δ_i=∂_i h_L（从 g=1 的 Poisson 恒等式），故
 **Δ_i−E_ρΔ_i=D_i ℓ**, 
 ∂_iρ_x−div_H(ρ_x W_i)=ρ_x D_iℓ.
因此遗漏 covariance 是实际 transported conditional log-score，并非 full low force；条件相对密度若在 transport 下 invariant，此项正好零。small KL alone 不控制它的低导数。原 U 偶对称，W_i 在 (x,y)→(−x,−y) 为偶、G 为奇，D_iℓ 为奇，g=df 也奇，所以 covariance generally allowed，不能用 parity 略过。

本定理真有新 uniform active transfer component，但 Gate D 仍未过，未增加物理积分。

## 4. 升级：真全场 Q4 的任意固定阶矩与实际 transport L^p

不必停在实际 E Q4 一阶。由于 ψ 在 Fourier cutoff 内，∇Q4=4Pψ³, ||∇Q4||²=16||Pψ³||², ΔQ4=12Σ∫ψ² e_i²≤24 N Z。K′ 是正 Laplacian，〈ψ³,K′ψ〉=3∫ψ²|∇′ψ|²≥0。真实 physical L_phys 对 Q4:
 L Q4 = −4〈Pψ³,(K′+r̃)ψ〉−(2ũ/3)||Pψ³||²
        +4g̃〈Pψ³,P|∇′ψ|²〉+(4H̃〈Pψ³,e_0〉)+V^-1ΔQ4.
对 active term Young + uniform Bernstein ||∇′ψ||₄⁴≤C Q4，field 同理，r̃ bounded，N/V bounded，得
 L Q4 ≤ −c1 ||Pψ³||²+C(1+Q4).
而 exact 〈ψ,Pψ³〉=Q4 ⇒ ||Pψ³||²≥Q4²/Z≥Q4^{3/2}（Z=0 极限）。对 (1+Q4)^m，m≥1 fixed:
 L(1+Q4)^m ≤ −m[c1−16(m−1)/(V(1+Q4))](1+Q4)^{m−1}||Pψ³||²
                 +C_m (1+Q4)^m.
当 V≥32(m−1)/c1，保留至少半 dissipation，全域 Young 吸收右端 (Q4^{m})，得 stationary
 **E_{ρ±}(1+Q4)^{m+1/2}≤C_m uniformly in R.**
小于该 V 的有限多个 integer R 由真实 finite-R quartic tails 处理；不含 R-uniform parameter changes 对小 R 的无限序列。可截断 ((1+Q4)^m) 正当化真实稳态 Itô，已有 finite-R all polynomial moments。故 actual full Z、Q4(x) 任何 fixed p 阶均 uniform；特别
 **||W_v||_{L^p(ρ_s)}≤C_{p,d0}|v|, p<∞ fixed,**
对于有限相机 fixed v。这可以用 Hölder 将 weighted active G_H、reachable test gradient 的低阶积分费分离，**前提是这些方向的相应 L^q 也独立有界**，没有自动得到投影后的 signed response 或 Jp 率。这个升级真实处理 active field moments，并没有使用被动/Gaussian 替代。

## 5. 不局限有限 support：真实 all-low transport 的 spatial L4 费用

上面 pointwise Witten comparison 可不把 ∫ψ² E_v² 粗略换成 Z||E_v||∞²，而保留
 |W_v(x,y)|² ≤(ũ/2)∫₀∞ e^-ct E_y^ν∫ψ_t² E_v(x)^2 dt.
这里 ψ_t=x+Y_t，x 真正冻结但初始 (x,y) 服从实际主动 ρ_s，仅为计算 exact Stein transport 的数学 semigroup。须控制其从真实初态的全场 L4，而不是假设已经达 ν_x。

令 U_H(x,y)=½〈y,D_H y〉+(ũ/24)Q4(x+y)≥0，D_H≥c，min U_*≤(ũ/24)Q4(x)。其强凸 Polyak inequality ||∇_H U_H||²≥2c(U_H−U_*), trace Δ_H U_H≤C N_H(1+Z)。由于 Z≤Q4^{1/2}≤C U_H^{1/2}，
 L_H^ν U_H ≤ C(1+√U_H)−2c(U_H−U_*) ≤−c U_H+C(1+U_*).
对 (1+U_H)^m，扩散链式法则额外同一个 ||∇_H U_H||² coefficient，V sufficiently large fixed m 时吸收，得到 conditional moment differential bound
 E_y(1+U_H(x,Y_t))^m ≤e^{-c_m t}(1+U_H(x,y))^m+C_m(1+U_*(x))^m.
原实际 ρ_s all Q4 moments 已证，D_H bounded、Q4(x)≤C Q4(ψ)，从实际初态平均即
 **sup_{t≥0} E_{x,y~ρ_s,Y_t|x,y} Q4(x+Y_t)^m≤C_m.**
小 R finite 同上一节处理。注意不是用 active global invariant law 当 clamped passive invariant law：这是明确的 nonstationary estimate。

现在 spatial Hölder ∫ψ_t² E_v(x)^2≤||ψ_t||4²||E_v(x)||4²。用 resolvent integral Jensen、上述 moments，以及联合真实 low x 的 Hölder，对 fixed p≥1 得
 **||W_{v(x)}||_{L^{2p}(ρ_s)} ≤ C_p [E_{ρ_s,L} ||E_{v(x)}||_{L4(space)}^{4p}]^{1/(4p)}.**
这对 v(x) 支持任意数量 low modes 都成立，不产生显式 d0 或 sup Fourier 计数；欠费变成**真实 reachable low derivative 的 spatial L4**。对 deterministic v(x)=v，还可利用 frozen-low joint evolution 从 translation invariant actual 初始出发，ν kernel translation equivariant ⇒ ψ_t distribution translation invariant. 则 E∫ψ_t² E_v²=E Z_t ||v||², yielding
 **E_{ρ_s}|W_v|² ≤ C||v||²**
对所有 deterministic low vectors，不需 d0。

若 r 为真实 bounded reached high-centered test，||r||∞≤M，并且 v 的 spatial L4 moments 受控，Hölder interpolation 进一步
 |E r W_v·G_H| ≤ C_p [E||E_v||_4^{4p}]^{1/(4p)} M^{1/p} ||r||₂^{1−1/p} ||G_H||₂, p>1
（由 ||r||_{2p/(p−1)}≤ M^{1/p}||r||₂^{1−1/p}）。这样只需要实际 G_H 的 L²，而非全局更高 G 矩，保留 high-centered r 的真实衰减；若 r 为 Q compressed evolution 未证有界，则不能用该式。v=∇q 的 spatial L4 reachability 仍是真正目标，不能由相机有限维假定。该升级给 all-low directional transport 的实际物理价格，是对 prior explicit Fourier mode count 的消除，而非 Gate D final.

技术补充：上述 m-dependent large-V 吸收也可统一替代为以 A_m+Q4 或 A_m+U_H 作 polynomial Lyapunov，A_m 足够大（仅依赖 m,c1,V_min>0），使扩散 chain coefficient 16(m−1)/(V(A_m+Q4))≤c1/2，或 (m−1)/(V(A_m+U_H))≤1/2。如此无需单独处理有限小 R；大常数仅依赖固定 moment order/physical margins，不依赖 ξ。这没有改变上述估计。
