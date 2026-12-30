# 夜间并行轮 05：原尖谱模型的确定性平面相界偏置与真实二模径向电流

**Gate D OPEN。** 本轮基于原物理 drift 的三个精确恒等式；明确区分 bare deterministic 界面、实际有限 R 稳态、跨尺度临界族。未新增积分。关于非守恒活动模型界面可参看 [Ziethen et al., Nucleation and time-reversal symmetry breaking in nonconserved scalar field theories, arXiv:2607.05194](https://arxiv.org/abs/2607.05194) §III；其小噪声大滴理论不等于本项目原固定噪声 sharp cutoff 的真实临界证明。下列尖谱乘积/相机恒等式直接推导。

## Gate 1：尖谱投影不能消去原零外场 bare 平面相界偏置

考虑原确定性场漂移的一维孤立 planar front 极限（条件为可微、φ' 在物理谱投影 P 内且可积、各项分部积分可合法取无限域极限），原双稳态 τ<0、均匀端点 φ_±=±sqrt(−18τ)。有
```
−c φ'=9 φ''−τ φ−P φ³/18+aP(φ'^2).
```
与 φ' 配对。P 自伴且 Pφ'=φ'，所以**sharp cutoff 项精确消除于这一配对**，不是近似局部化 P。保守项为端点差 [9φ'^2/2−τφ²/2−φ⁴/72]，因对称端点及 φ'→0 为零。得到
```
−c∫φ'^2 = a∫φ'^3 .
```
因此原 a>0 的任一非平凡单调上升 front，若存在，必有严格 c<0；静止单调对称端点相界不可能。下降 front 的符号对调但 favor 的均匀相同。外加共轭场会在此配对新增端点势差，原零场不允许借它抵消。

此项严格适用于满足上述 spectral/limit 条件的**原 bare deterministic front**，不证明无限域 band-limited front 存在，也不排除非单调界面、真实有限噪声热修正或不同实际重整化临界均衡。它精确定位了何谓从无噪声偏置进入真临界零场时必须被实际随机涨落抵消的物理债务。不能以 mean-field 或小噪声相界替代真临界点的统计证明。

## Gate 3：真实 stationary translation current 中的原主动项恒等式

原实 Fourier 场物理平移生成向量 T_i(X)=D_i X（谱 cutoff 不破坏平移）。唯一真实 finite-R stationary density ρ 平移不变 ⇒ <∇logρ,T_i>=0 点态，原 passive 势 translation invariant ⇒ <−∇U,T_i>=0。故真实 stationary current j=b−V^-1 ∇logρ 满足
```
<j,T_i>=a <|D X|²,D_i X> .
```
右端完全无未知 score、无 conservative hidden return。逐场 Cauchy 得真实 EPR 下界
```
V E||j||² >= V a² E[ <|DX|²,D_iX>² / ||D_iX||² ],
```
分母零时定义为0。原 cutoff R≥2 取一维显式实场 cos x+sin2x，三重导数积分非零（归一化坐标 `avg(-sin x+2cos2x)^3=-3/2`，物理波数因子保留）。实际非退化原扩散 finite-R 正密度，连续非零集有正概率，因此此方向下界严格非零。空间反演使有符号平移 torque 均值零，故不能用均值判断 EPR。该真实静态式未付 critical scaling 或 UV subtraction，不能宣称奇异耗散 gate PASS。方向是平移生成向量，非用户自选微观不可测“伪相机”替代协议。

## Gate 2 / 3：共同 a,b 二模的真实 projected current 完全是强度空间电流

取原两个共同非共线 wavevectors a=(1,0,0), b=(1,1,0)，每模含完整实 cos/sin partner z_i∈R²。平移在两个相位上独立满射 torus，且空间 inversion 对两个 z 同时 complex conjugation。真实原稳态边缘 p(z1,z2) 平移不变；其 marginal projected drift/current `jbar_i=E[j_i|z1,z2]` 正确等变。独立旋转 ⇒ 任一 jbar_i 只能写作 radial+angular
 jbar_i=r_i(s1,s2) z_i+u_i(s1,s2) J z_i，s_i=|z_i|²。
空间反演同时翻转两相位，但 s_i 不变，故 u_i=−u_i 即 **两个共同模 angular current 严格为零**（远离 z_i=0，连续延拓）。这个结论适用于实际固定驱动，无需小 a、被动态或 Gaussian latent。

在真实强度坐标 s 的 marginal law w(s) 中，polar Jacobian 在二维 cos/sin 对是常数；实际 projected Ito drift 为 β_i(s)=2 z_i·E[b_i|z]+4/V，扩散 generator coefficient 4s_i/V。由径向 stationary score，**真实强度概率流**
```
J_i^s(s)=β_i(s) w(s)−(4/V) ∂_{s_i}(s_i w(s))
        =2 z_i·jbar_i(z) w(s).
```
在正象限 div J^s=0；原 full current marginalization 保留无流边界。s_i 的真实路径一般非 Markov；上述只是瞬时 generator projection 与 stationary current，未误称它 Markov。弱源展开也继承旋转/反演，故 ROUND02 已证 R3/R4 实际 bare-J² shared marginal 非零电流**必须是真正的两强度之间的径向非平衡电流**，不能归因于隐藏角相位、可逆传播或额外第三模。该结论对物理 total weak β² 同成立。

任意紧支撑强度测试 f,g，实际二帧时反差的 h=0 导数为 2∫ f ∇g·J^s；非零 J^s 保证存在纯强度局域测试非零。固定 h=.004 仍需真实传播控制，现有 spectral 反例告诫不能自动排除长时抵消。只看 s1,s2 线性 cross covariance 也可能抵消，不能仅靠这一统计判零。此结论提供了可独立量化 J² 共同通道竞争的真实最小商空间；若其 actual 缩放早于 A 的 Jp 目标，则 ROUND01 shared-sector obstacle 生效。当前仅 finite R 弱方向证书，未建立跨尺度强度时反 tensor rate。B/A 额外第三模引入 relative phase，不能与 shared 平移方向混为一谈。

三关继续 OPEN。最关键仍是真实固定噪声下的原临界存在/排除，以及 shared 强度方向固定物理 lag 的实际跨尺度控制。