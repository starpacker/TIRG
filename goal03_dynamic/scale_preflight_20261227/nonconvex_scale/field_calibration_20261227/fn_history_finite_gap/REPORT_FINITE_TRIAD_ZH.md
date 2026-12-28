# R4/R5 原冻结帧距 h=.004 的真实被动弱 B 三点见证：严格非零
独立校准连续偶被动参考；冻结实际二进制 r,u,m,g，原相机 B/原始 .004 工程帧距。无主动采样、无新物理轨迹、无确认、与原离散 MH 分开。数学目标是弱系数，不是有限驱动实际 KL 或额外临界指数。

## 1. 可观测量与严格静态三点电流
使用原 B 可见的非共轭三模 i=(1,0,0),j=(1,1,0),m=(-2,-1,0) （后两者来自相机读数共轭），P=Re[Y_i(0)Y_j(0)Y_m(h)]，是原冻结五帧边缘的原始未归一化多项式。定义 epsilon 扰动 g_actual=epsilon*g_R；任意同阶均匀场斜率是梯度，不贡献一阶时间反演奇电流。J 是冻结 g_R 所乘物理漂移的精确 μ solenoidal projection，并非 g=1。令 f=Xi Xj,z=Xm，λ=K+m_reference，α=λ_i+λ_j,β=λ_m。

以 W 为 f∇z 的实部和完整 cube orbit average；减去 Gaussian 梯度 b∇Re(XiXjXm)，b=λ_m/(λ_i+λ_j+λ_m)，得精确 δν W_s=0。24 个不同有序方向由 48 群作用得到，整体无漏项；取形式共轭协向量时每个 real orientation 已有反向 conjugate，不再额外除二。Gaussian Hodge 1阶反对称 B 精确重建 W_s；δμδμB=0，因此 b residual Hodge vector Z=(δν−δμ)B。重用完整静态 a-side Y 的严格真实范数（R4 .131，R5 .268239738012），得到
  E Re[f J_m]=C_new−<Pgrad Y,Pgrad Z>, |cross|≤||Y||||Z||,
其中 C_new=E[Vsol·W_s] 已以匹配实际二进制的 Gaussian Poisson 控制与真实 density CV 外包，非静态抽样。R5 C_new[-.001647054,-.0012701036], ||Z||≤.001011352855；真实静态上端 -.0009988186509。R4 静态余量更大。两条原相机 radial 静态 K_B 证书不与这条 bare triad 见证混用；此处使用同一真实 Hodge source Y，W 换成原读数合法三点函数而另证静态量。

## 2. 真实被动 semigroup Duhamel（无将零时导数当离散见证）
令 T_t=e^{t L_p}，t=h-s。弱时间反演差
 d_h=[epsilon]E(P−PΘ)=2 Re ∫_0^h E[(T_t f)J·D T_s z]ds.
写 F_t=T_t f−e^{-αt}f,G_s=T_s z−e^{-βs}z。定义 ΔP_a=P_a+λ_a X_a（真被动 drift），R_f=X_i ΔP_j+X_j ΔP_i,R_m=ΔP_m，精确 L_p f=−α f+R_f,L_p z=−β z+R_m。Duhamel 展开为 leading + e^{-βs}<F_t,J_m> − e^{-αt}<G_s,J·∇f> + <F_t,J·∇G_s>；第二单项用实际无散性移动梯度。不假设全被动态凸，真实 Hess U>=r（R4/5 r<0），梯度半群范数 e^{max(0,-r)s} 有限保障。

精确局部付款：
 CP=||J_m||_2 ||R_f||_2,
 CQ=||J_i||_2 T_j+||J_j||_2 T_i,
 T_a²=||X_a R_m||₂²+2h(||R_m||₂²+||X_{-a} R_a||₂ ||R_m||₄²).
T_a 由 Markov Jensen、实际可逆性以及 L_p|Xa|²=2−2λa|Xa|²+2Re(X_-a R_a) 得出（去掉负项并用 L² 收缩），不引入全局正凸性。混合项 Ccross=||J||₂ ||R_f||₄ e^{max(0,-r)h} ||∇R_m||₄。高 camera 局部 J_a 用真实 Vsol_a + PgradY_a；立方群不变，||PgradY_a||≤||Y||/sqrt(该 shell 轨道模数)，并未用全流范数重复付款。J 总范数由 Gaussian 渐近梯度扣除后的完整 Vsol 高 + 低 β0 常量扣除给严谨收缩界。

因此
 -d_h≥2h[e^{-h max(α,β)}(-Re E[fJ_m])−h(CP+CQ)/2−h² Ccross/6].
所有付款为真实被动态数学上界。原粗 HC 单项上界导致 R5 下界负，保留 FINITE_TRIAD_R5.json。之后按 Fourier charge-block 图求真实 Gaussian L4，再结合严谨 density 多 p 插值；导数∂_{X_k} 对每个固定 k 及源 Wick 单项式删除 k，系数乘次数，质量 v 变为 v n_k/s_k，故可直接累计导数 charge cuts。复多项式 P 与其 conjugate 形成实 Hilbert 二分量（单位变换），||vector||=sqrt2 |P|；导数张量输出 charge k−m（及其共轭）保证总 charge=0。全部正 block 叠加后平方、无样本估计。L4=>L^{4p/(p−1)} 使用 OU hypercontractivity：先将 degree n 放大 ((4p/(p−1)−1)/3)^{n/2} 再按图矩付款。严格 native 守卫为长双精度，全部积累绝对质量向上 1e-8（block square 1e-7）；直接有序 Fourier fixture 与现有归档 norm JSON 逐字节相同，R4/R5 全态 residual/gradient fixture 最大 8.47e-18。

## 3. 原 h=.004 全部付款及严谨正下界
| R | leading 下界 | 单项付款上界 | 混合付款上界 | -d_h 下界 |
|---|---:|---:|---:|---:|
|4|.001218890344779|.000237689661465|.000011732727920|7.755743643e-6|
|5|.000824635914561|.000688655731651|.000058907167212|6.165841255e-7|

R5 完整 J bound 3.941109448，camera 局部 .626762878/.533976664/.375773879；∇R_m 真 L4≤8.385769684（原粗 HC 47.31296），R_f 真 L2≤.319361695。全范数、图、真实密度比较器和静态 C 区间分别可复算。

## 4. 原独立噪声读头与 weak KL
三模噪声独立、圆对称且零均值，在此 distinct nonconjugate 三点期望中不改变信号。单时刻被动 marginal 真实 μ×noise 至 Gaussian reference×noise 的密度 L² 上界 D₂ 不变；Gaussian E|Ya|^12=6!(s_a+nu_a)^6，故 Eμ|Ya|^6≤D₂ sqrt720 (s_a+nu_a)^3。三时刻因子 Hölder 得 E0 P²≤D₂ sqrt720 ∏(s_a+nu_a)，E0(P−PΘ)²≤4E0P²。由实际弱路径响应 score Cauchy（前后相对 score 条件到原五帧；现有 weak-response 假设下），保守 weak KL epsilon² coefficient ≥ d_h²/(8 E0P²_upper)。R4 ≥2.896516187e−9、R5 ≥1.702494435e−11；换为实际工程 g² coefficient 分别 ≥9.655053957e−6、≥7.093726816e−8（除冻结 g_R²）。即便把噪声方差保守翻倍，仍正。这是五帧方向弱系数下界，因为这里只用两帧边缘，未变更确认相机或帧距。

本证书不控制从 epsilon→0 到实际固定 epsilon=1 的非线性剩余，也不证明完整 B/A 对比、标度指数 θ 或 Gate D。R3 合作者的不同 r 校准路径另列，不冒称三尺度同参数族已经完整实际 finite-g 验收。未开启任何确认数据。
