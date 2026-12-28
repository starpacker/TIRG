# 共用 neutral 功率固定帧距：signed source ODE 的最小可行性及 degree10 障碍

原 R3 actual continuous steady, h=.004，原五帧与两 common modes 不变。全部仅数学，未启动新的 graph sweep、未采样实际路径。接 ACTUAL_NEUTRAL_POWER_SECTOR_ZH.md。旧 absolute M3-product 上端代理有严格下端 >.25285，不能支付 .08323 的原差分门槛。本节改用源 ODE，保留有符号静态曲率与动态误差的独立价格。

设 f=S_a−P_a,g=S_b−P_b，F(t)=μ[fP_t g−gP_t f]。α=2q_a=23.948,β=2q_b=41.948，旧原 q 的 reference 只作精确 algebra shift，与真实 L 不混淆。定义 F_r=(L+α)f,G_r=(L+β)g。由逐侧移动 L，精确
 (∂+α)(∂+β)F=S(t)
 = μ[(L†+α)f P_t G_r−(L†+β)g P_t F_r].
F(0)=0，S(0)=F''(0)+(α+β)F'(0)。
令 K(t)=(e^-αt−e^-βt)/(β−α), H(t)=∫_0^t K, C(t)=K+(α+β)H。真实式
 F(t)= C(t)F'(0)+H(t)F''(0)+∫_0^t K(t−s)[S(s)−S(0)]ds.
在 h=.004 选固定数学权 c=C(2h)/C(h)，用原五帧同样两个 lag 的 neutral 统计组合 F(2h)−cF(h)，精确消 F'。传输核 W(s)=K(2h−s)−c 1_(s≤h)K(h−s)。曲率系数 D=H(2h)−cH(h)>0。展开 S(s)=S(0)+s S'(0)+余项，令 M2=sup_(0≤s≤2h)|S''(s)|。则
 F(2h)−cF(h)=D F''(0)+Q1 S'(0)+ε2,
 Q1=∫ W(s)s ds, |ε2|≤Q2 M2,
 Q2 可保守取 ∫ K(2h−s)s²/2 ds+c∫_0^h K(h−s)s²/2 ds (非 exact signed W absolute integral).
所有系数通过 neutral_signed_ode_budget.py 精确 Fraction intervals：对 exp 或 ∫exp(v) polynomial kernel 使用15/16交错 Taylor，v t<1，各项单调衰减。NEUTRAL_SIGNED_ODE_BUDGET.json SHA c89b8f1c0d6e3f41291fae914c32b4be4f5c6256f833485c8b3f648d28b557c8 保存 rational endpoints。Outward convenient:
 c≈1.9861618677673818,
 D≥.0000123454584400119,
 Q1≤.0000000551006800318490 (positive),
 Q2≤.000000000173932256666332 (triangle envelope).
原 certified |F''(0)|≥.0003329285108697155664，static signal≥4.11015509443712e−9。故 exact sufficient criterion
 5.51006800318490e−8 |S'(0)| +1.73932256666332e−10 M2 <4.11015509443712e−9.
S'(0) alone threshold .07459354, M2 alone 23.63078. 更紧 piecewise |W| preview would allow M2≈30.7，但此页不依赖浮点 quadrature 或根定位。No actual S',M2 bound yet, no finite-gap sign.

## Actual S'(0) source and highest-degree check

通过真实 stationary adjoint 向右移 score，完全不需未知 reverse derivative:
 S'(0)=μ[f(L+α)L(L+β)g−g(L+β)L(L+α)f]
      =F'''(0)+(α+β)F''(0)+αβ F'(0).
L 的真实 cubic drift每次升两次，f,g degree2，故最高 degree10 source =S_a N3³ S_b−S_b N3³ S_a, N3=−Pφ³·∇ 乘 (u/6)^3。常数中心化/参考 rates 不改变此项。用实际原 R3 123-mode sharp projector 的 deterministic exact convolution jets 检查 (neutral_degree10_fixture.py; NEUTRAL_DEGREE10_FIXTURE.json SHA d1c1d437ff61f09b07305dc5e4b388fb7220f9abd18433e5f7624ec686593d6c)：取 X_±a=1, X_±b=2, others0，N3³ Sa=−802662, N3³ Sb=−1578048, hence top=1632600≠0。不是 actual stationary 样本，只检验代数。纯 passive homogeneous cubic 最高项**不在点态自动取消**；原 u=1 时乘1/216。一次严格 stationary IBP:
 μ[fL³g−gL³f]=−μ[(Lf)L²g−(Lg)L²f]−2μ[Γ(f,L²g)−Γ(g,L²f)].
最后 gradient 项最高 degree6，第一项仍 degree10；在同一精确 fixture，N3 Sa=−54,N3 Sb=−144,N3² Sa=5406,N3² Sb=11880，Wronskian=136944≠0。所以这种低阶 IBP 不消 highest term。进一步 stationary polynomial identities 也许能降阶，但未找到可核查 degree≤6 reduction；不声称数学上不可能。

真实 odd/even decomposition L=L0+B：纯 L0³ 项为偶，actual μ_s 下不自动零（μ_s 不是 passive μ0）。与真 passive Gibbs μ0 的均值确为零，由其 selfadjoint L0；如果独立求解 true passive Poisson L0 ψ=P0 for P0=f L0³g−g L0³f（中心 under μ0），则 true mixed stationarity μ_s L0ψ=−μ_s d Bψ 给 exact physical asymmetry source替代纯 passive part。这是合法的非多项式 signed route，但要解决新的 degree10 forcing passive inverse 及实际 projected d pairing，旧 Gaussian/degree≤6 graph 不能无证明替代。其余 single-B terms odd degree≤9、two-B terms even degree≤8； parity 不把这些最高次全部消掉。旧 protected triad 和 closure graph 的 source orders 及高 stream rank7/8 不能覆盖这条 signed rank9/10 source；没有传播 S'' 的真 generator residual cert。原 absolute LF/LG prices 达数百且未证明此 source cancellation。

结论：最小 finite-gap signed ODE 目标现在可明确重现，静态 S'(0) 只需 ~.075 accuracy 但非直接已有 moment；即使支付，仍需实际 S'' 23.6 以下或更精确 signed kernel 整体控制。无理由启动庞大 graph sweep：要先获得真正 degree10→低阶 stationary reduction 或新 passive inverse source 以及 propagation bound。本次无物理积分、无固定 .004 sign、Gate D 不通过。
