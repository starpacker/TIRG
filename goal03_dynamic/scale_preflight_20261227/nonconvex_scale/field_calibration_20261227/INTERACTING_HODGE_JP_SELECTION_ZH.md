# 真实相互作用 Gibbs 下的精确 Hodge 双场选择规则与混合路径 score

**范围：** 实际有限 Fourier 截断 M1 的偶被动参考（任意 u>0, r 允许非凸），沿独立校准候选的真实物理主动漂移 B=β+H e0。以下双参数族是同一原 ε 直线的数学分解/对照，不是新相机、新物理数据，也不是原模型固定 ε=1 的 Gate D 结果。需证明 Hodge 场向实际 RG 本征场 J,p 的匹配，不能把数学参数直接等同于 RG 本征振幅。

## 1. 真相互作用 Hodge 分解具有全历史约束

令 μ∝exp(−U) 为实际偶被动 Gibbs（非 Gaussian），L0=Δ−∇U·∇。在 μ 加权梯度投影下写
 B=V+∇χ, δ_μ V=0, E_μχ=0，
V 为真无散概率流速度的一阶切向。χ 包含均匀场的纯梯度及所有与相互作用相关的 Poisson 响应。有限盒的 coercive Gibbs 提供适当 domain；必要时先作有界光滑近似并在相应加权范数证明极限。

相机 A 的三复数波矢首坐标均为奇整数。设 R=整体场反号 × 空间平移 πe_x，那么所有 A 读数的无噪坐标 pointwise 固定；独立圆对称噪声不改事实。μ 对 R 不变；B 是 quadratic active + 常量 field, R 推前 B*=-B。由于加权梯度与无散投影与该正交对称交换，R*V=-V、R*∇χ=-∇χ。

定义双参数真实空间 drift
 L_{j,p}=L0+j V·∇+p ∇χ·∇。
**原 frozen 物理线仍是 j=p=ε**（ε=1 原主动候选）。对存在保守 stationary realization 的数学纯 j 轴（或已构造的有限非爆炸截断逼近）:
- μ 是 L_{j,0} 的精确不变律，因 δ_μV=0；
- 真实稳态反向生成元 L_{j,0}†=L_{−j,0}；
- R 推前完整正向路径等于完整反向路径；
- A 的观测核对 R 固定，因此对任意时间长度、采样、匹配独立噪声，I_A(j,0)=0。

这条结论在**真相互作用 Gibbs** 下成立，不依赖 Gaussian 或仅二阶相关。纯 p 轴是势能 U−pχ 下的可逆扩散（若该势仍可积/非爆炸），I_A(0,p)=0。两个轴都不允许完整观测方向差，混合项必须出现。

实际 R 将 (j,p)→(−j,−p)，A 的每条观测历史固定，因此其 signed direction density contrast 在同时反号下为偶。如果微扰正则，A 的 signed contrast 展开仅 m,n≥1、m+n 偶，最早为 jp。所有沿物理 Hodge 纯 j 轴的 j^k 均严格消失。这不是声称有效 RG 的 J² nuisance 自动零：RG J 本征方向一般在该真实 Hodge 坐标中带有势能/观测混合部分；若 p_Hodge 含 O(J_RG) 投影，就会生成 J_RG²，仍须算出匹配。

## 2. 精确混合 jp 路径差，去掉未知二阶稳态端点

采用 passive P0 完整路径与工程 D=1。记 A0=−L0，A_v=V·∇（反自伴）。平稳密度相对 μ：
 - H_j=0（纯 j 轴 μ 精确 stationary）
 - H_p=χ（已中心）
 - H_jp=−A0^−1 A_v χ （方程来自 −A0 H_jp−A_v H_p=0）。
此处 H_jp 指 jp 系数，不是乘 2 的混合 Taylor Hessian。完整路径 Girsanov：
 M_j=(1/√2)∫ V·dW, M_p=(1/√2)∫ ∇χ·dW,
 Q_jp=(1/2)∫ V·∇χ dt。
混合动态 likelihood 系数 M_j M_p−Q_jp。真实稳态路径 jp 系数因此为
 R_jp=H_jp(X0)+χ(X0)M_j+M_jM_p−Q_jp。

由于 V 与 μ 加权无散，Stratonovich 写法 M_j=(1/2)∫ V∘dX，严格 odd under path reversal；保守 M_p=(1/2)[χ(Xt)−χ(X0)−∫ L0χ dt]；Q_jp 偶（时间积分的静态 observable）。故 complete-path signed mixed coefficient 精确为
 U_jp=R_jp−R_jp∘Θ
     =H_jp(X0)−H_jp(Xt)+M_j [χ(X0)+χ(Xt)−∫₀ᵗ L0χ(X_s)ds]。

记 E 为所有首末 state endpoint L² 函数的和空间闭包。实际两个方向拥有相同首末平稳边缘，因此 E0[U_jp|X0]=E0[U_jp|Xt]=0；故
 U_jp=(I−Π_E){M_j [χ(X0)+χ(Xt)−∫ L0χ]}。
消去了未知最高阶稳态 H_jp。最后条件期望到固定 A 五帧 y：
 S_A,jp=E0[U_jp|Y_A]。
任何固定 bounded reversal-odd 测试 F_A 的混合系数就是
 E0[(F_A−Π_E F_A) M_j (χ(X0)+χ(Xt)−∫L0χ)]。
Π_E F_A 在带噪扩展路径空间定义，合法使用已冻结读数。所有符号/2 倍来自完整路径与其 Θ 之差，KL leading coefficient=1/2 E[S_A,jp²]（若一致的概率密度展开及余项成立）。

这提供从真正相互作用的 Hodge 流、可逆势 χ 到**实际五帧混合 score**的精确定理；不再从等时 skew、Gaussian Fisher 或静态 curl 直接猜时间信息。若该投影非零并具有 RG 稳定极限，配合 J,p 实际 scaling，可得到非单一 2mω 的指数机制。若投影在固定点退化或势能场与流场同一指数，不能称为新指数。

## 3. 高斯本征方向和真 Hodge 轴不是同一对象

另一协作线的一圈 J、p、M 场与 Gaussian 同预算的 bounded response matrix已可分离 Jp、J²、JM、Jc。此处 exact all-history cancellation 告诉我们在正确真 solenoidal Hodge 坐标中纯 V 不会给 A 时间箭头；因此在实际 RG J eigendirection 出现的 J² 是由其 accompanying conservative/readout component 或其他 operator mapping，而非“两个纯 stationary currents 自己就可恢复 A”。固定点 p 的独立标度仍须证明非零匹配，并排除混合次项的抵消。实际 B 原帧距 weak positive 是必要的第一支柱，不替代 A 的 mixed score projection。

无新物理数据、无确认集。本桥仅是理论恒等式；要给数值下界，需要真实 passive semigroup、χ/V 的实际 Poisson 证书、bounded F 的签名及端点 projection residual。对固定 ε=1 所有更高 mixed 阶的统一余项仍需付清。
