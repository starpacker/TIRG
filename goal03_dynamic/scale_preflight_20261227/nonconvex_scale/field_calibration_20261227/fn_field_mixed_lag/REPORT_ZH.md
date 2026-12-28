# R5 数学控制族：真实相互作用半混合响应的有限时滞证据

原 R5 偶被动 Gibbs、原 A 三复数观测方向，显式数学控制族 V=δμ B 和同通道 E=−φ²/2 切向。非原 M1 的 RG 匹配、无新物理样本、无相机替换、无 Gate D 判决。引用上游严格瞬时半混合系数 [-.0003195347468173,−.0001627625509297]。令 K(F,G)=−Eμ[∇GᵀB∇F], L 被动真实生成元，P_t=e^{tL}。真实有限 lag 半混合为
H(h)=∫₀ʰ [K(P_s U',P_{h−s}W)+K(P_s U,P_{h−s}W')]ds.
符号按上游定义。

## A. 严格正 lag 区间（很小）

Hess U≥−2I，故对所有多项式 f，真实 P_s 满足 ∥∇P_s f∥₄≤exp(2s)∥∇f∥₄；Duhamel 给 ∥∇(P_s−I)f∥₄≤s exp(2s)∥∇L f∥₄。B 线性，精确高斯 HS² .08767802988158；已认证 μ/ν D4 与 Gaussian 向量四次矩 ≤3(E B²)² 得 ∥B∥_{L²(μ;HS)}≤.482367330993。
G_d,L_d 是二次/三次观测词 ∇f,∇Lf 的 L4 上界。由 Hölder，
|H(h)/h−H'(0)| ≤ h exp(2h) C, C=B₂(L₃G₂+G₃L₂).
（每个 s+t=h，按两项合并。）

lag_radius.py 用全场 R=∥X∥，Gaussian radial Jensen，实际 Gibbs Hölder；严格半 margin lag 1.0676591141e−12。lag_radius_local.py 用局部卷积上界 C₂(p)≤Σs²、C₃≤Σs·Σs²、C₄≤(Σs)²Σs²，所有项均正；D=真实−OU 坐标漂移 =−ℓX−u/6 :φ³:，ℓ=.00176005（实际 binary 参数）。局部梯度界用向量 Gaussian HC 以及 ∥∇F∥₂≤sqrt(dλ_max)∥F∥₂，实际 Gibbs D8 Hölder 将 q=32/7。得到
C≤1175064.281272，**所有 0<h≤3.4628435551e−11 保持严格负号**（至少半静态 margin）。此范围不覆盖 h=.004，不可暗示原冻结帧距已证明。

## B. 固定 .004 的 OU 偏差绝对值路线失败

同伴独立证据 OU trial 在真实 μ 的积分半混合为 [-1.0242777433e−6,−5.3288172397e−7]；须真实−OU 绝对误差 <5.3288172397e−7。对 Q_t Gaussian OU 考察 P_t−Q_t=∫₀ᵗP_{t−s}R Q_s ds。Q_t 作用后的原 cubic 原始单项式系数衰减，额外线性 Wick 修正上界为每个 E_pX_c 的 s_cX_{p+c} 绝对系数；纯二次原词无自收缩。正 Wick majorant 得 J2=∥∇R Q_t f₂∥₄≤1116.760417,J3≤30513.582715，全时刻成立。积分两交叉项及双误差：
|H_real−H_OU|≤B₂ e^{2h}[ h²(J₃G₂+J₂G₃)+h³ J₂J₃/3] ≤4.569920371.
此粗界远超 5.3288e−7；没有证明实际误差大，不能作为真混合响应为零的结论。局部尺寸诊断也表明 ℓ 小不意味 Wick cubic 小：camera D_p Gaussian cubic L2 约 .4534/.4357/.3956。下一步必须使用有号抵消。

一阶合并 transport 恒等式（B 的 convention 如上）：设 R=D·∇，则
K(Rf,g)+K(f,Rg)=Eμ[R κ(f,g)+∇gᵀ((D·∇)B−(∇D)B−B(∇D)ᵀ)∇f],
其中 κ=−∇gᵀB∇f 是未取期望的局部 bracket。可对合并有符号多项式作 Poisson 控制，尚无其积分与高阶余项界。

## C. 更一般的严格结构结论：所有正 lag 解析，零点孤立

固定有限 Fourier 谱，c_R=min_{||X||=||Y||=1}∫φ_X²φ_Y²>0：连续紧致球面取最小，非零实解析 trig polynomials 的乘积不可能几乎处处为零。于是 Hess U≥r I+(u/2)c_R ||X||² I。A=−L 的被动 Bochner 恒等式
∥Af∥²=E∥Hess f∥²+E ∇fᵀHessU∇f
控制 ∥||X||∇f∥₂ 由 graph norm(A)（使用 ∥∇f∥₂²=<f,Af>）；先对光滑紧支撑函数，以截断/闭包延拓。B(X) 线性，故 K 是 D(A)×D(A) 连续双线性形式。

两端多项式在 D(A)，复数 z 且 Re z>0 时 e^{-ζ A} 的 graph norm contraction 和 holomorphy 给出
H(z)=z∫₀¹ [K(e^{-za A}U',e^{-z(1-a)A}W)+K(e^{-zaA}U,e^{-z(1-a)A}W')]da
是右半平面 holomorphic（复双线性延拓，a=0/1 固定一端；graph norms 一致有界，可用 Morera + Fubini）。因此真实正 lag 混合响应实解析。结合 H'(0) 严格负，H 不恒零，故任一正有限 lag 的零点只能孤立；可在 .004 任意邻域找到普通共同 lag 非零。这个结论既不等于证明 .004 非零，也不允许更改冻结相机/帧协议。它证明数学控制族的瞬时混合效应不能在整个正时滞区间消失。

**原 h=.004 仍未证明；原 M1 物理驱动、RG 映射、Gate D 均不改。**
