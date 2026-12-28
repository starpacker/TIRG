# 真 M1 四标签条件方向信息的精确 RG：混合源、耗散与隔离条件

适用任意真五帧有限盒电影、同一固定帧距 h=.004、已有噪声与相机。四密度 P_{στ}，σ=物理驱动符号，τ=时间方向；等权 M。记 a=E[σ|Y], b=E[τ|Y], c=E[στ|Y], k=c−ab，e=k/(1−a²)。原 A 全电影由于平移驱动符号反演 a=c=0；B 原全线性电影允许 a,c 非零。仅取 b,c 双模功率（或其他符号偶读出），则 a=c=k=0 恒等，不意味时间箭头 b=0。

## 1. 逐步去除观测的真信息流

参考任意 reversal/sign-invariant nondegenerate Gaussian, 不是高斯动力学近似。其 covariance split C=C_L+C_H, Q=dC_H/dt>=0, w_{στ,t}=E_{γ_H}w_{στ}, m=mean w, 各比值 a,b,c 满足
 ∂_t f=L_m f, L_m f=(1/2)Q:∇²f+∇log m·Q∇f.
对任意平滑 F(a,b,c)，运动中的 Gaussian base 精确抵消 divergence：
 d E_{γ_L}mF/dt=−(1/2)E_{γ_L}m Σ F_{ij}∇f_i^T Q∇f_j.
严格推导从内点、正 m、有限 smooth moments 开始；端点/L²/Fisher 极限按有界截断和 conditional expectation 收敛，不许对发散 KL 偷换极限。下文 Hessian 公式仅在积分有限的内点成立，其积分版本通过分开非负耗散得到。

k 并非同一线性流的解：
 ∂k=L_m k+∇a^T Q∇b.
初始 c=ab 也不能推出后续 c=ab。对两个方向的联合条件估计，消除观测可以通过 Simpson covariance 生成条件关联，或擦除其已有部分，而非仅衰减。

## 2. 精确条件时间方向增益平方流

w_±=(1±a)/2, d_±=(b±c)/(1±a)=b±(1∓a)e.
定义 F=E_M[(1−a²)e²]=E_M[Σw_σ d_σ²−b²]。
分别在 true sign-conditional mixture M_σ 和 M 上使用平方损失流，可得
 F′=E_M(|∇b|_Q²−Σw_σ|∇d_σ|_Q²).
利用 Σw_σ∇d_σ=∇b−e∇a 与 weighted variance：
 **F′=E_M[2e∇a^TQ∇b−e²|∇a|_Q²−(1−a²)|∇e|_Q²].**
第一项没有固定符号；后两项是严格非负耗散的负值。进一步
 F′≤E_M|∇b|_Q²−E_M[(1−a²)|∇e|_Q²].
不可将 F 写为“RG 单调量”。若存在独立证明对称性使 ∇a·Q∇b=0，则 F 单调；但 parity 并没有推出此点态正交，因为乘积与 e 的 parity 相同，积分 e∇a·Q∇b 一般允许。

## 3. 固定驱动真实 KL 增益（exact）

Ψ(d)=2d atanh(d)，Ψ''=4/(1−d²)²。固定驱动 orientation KL 的等权平均相对于隐藏驱动符号 KL 的差
 D=E_M[Σw_σ Ψ(d_σ)−Ψ(b)]≥2F.
同一个观测消除 Q 下
 D′=2E_M[|∇b|_Q²/(1−b²)²−Σw_σ |∇d_σ|_Q²/(1−d_σ²)²].
两项均非负，却不能保证差值方向。纯 current 参考可有 a=b=0,c≠0；故 D 或 F 的正值单独不能认证 Jp 选择。反过来，符号偶读出上 D=F=0 也不能排除纯 J² 时间箭头。

对任意最终读出格 C， k_C=E[k|C]+Cov(a,b|C)；因此必须为两个标签的条件残差付费，才能由 coarse cell 证明原始 k 非零。见独立四标签证据审计；旧 R3 p²/c² 边际界不足以直接证明 k≠0。

## 4. 对 Gate D 的真正含义

- 这是原实际电影后验的恒等式；无需新增物理积分，非 Gaussian dynamics。
- 精确有符号的交叉源明确表明“两个信息方向分别衰减”不足以证明相对优势；尤其 A 的 b,c power 上 k 恒为零，剩余的 b 必须直接控制。
- 在原 B raw 读出下，从冻结 M1 物理条件 current 证明 sign-conditioned orientation odds 的差及定向交叉源；比较原 A 双模功率的实际偶阶传播，而不是用符号分类能力代替 Jp。
- 保持物理源、h=.004、尺度、相机、验收不变。R3 有限尺度 IA<IB 条件界保留；跨临界族的 J² 排除、θ>0 与 Gate D 均未证。
