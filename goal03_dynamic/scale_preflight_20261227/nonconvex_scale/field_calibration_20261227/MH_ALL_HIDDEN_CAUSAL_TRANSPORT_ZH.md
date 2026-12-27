# 全部117个相机不可见自由度：精确直接力消去与中点保体积推进

冻结原 R3、零外场、g=.02、步长.001、真实 MH、被动48步制备及五帧完全不变。在52维奇平面运输之后，本轮证明可对**任一相机全部117个未见实自由度联合**构造可逆路径映射。特别有一个因果三角映射同时做到零 Jacobian 费与所有隐藏主动力精确移除。原相机方向 KL 的数值上端仍需变换后的门及保守恢复力定价；不宣称 Gate D PASS。

## 1. 联合非线性隐式映射的全域存在

P_H 是原相机未见117实维的正交投影，覆盖完整共轭对（含0），P_V 为已见6实维。对两台相机分别精确枚举 Fourier 卷积的全部输入和 H 输出，给
```
||D(P_H f)(x)||_F²≤(1233/625) J(x), J=∫|∇x|² .
```
取梯度能量闭凸椭球 J≤500 的 Euclidean metric projection Π_J，定义 g_H=P_H f∘Π_J。该投影非扩张，g_H 全域 Lipschitz L=√(1.9728×500)。保持0坐标不限制；原 f 与它无关。它仅用于定义运输，不改变真实物理核。

沿中央实际接受状态块（重复块同一自由状态），设 c0+cm=0，
```
Δc_i=h/2[g_H(z_i+c_i)+g_H(z_{i+1}−c_{i+1})].
```
对 sup-in-time Euclidean 范，中心化累计映射的收缩常数 κ≤16hL/2<.252，c(z) Lipschitz≤κ/(1−κ)<.337；所以 z±c(z) 均全域双射，保留相机坐标、实际原子和倒序。原有强度 cap 从属于数学位置映射，未改变真路径。直接力在两向真实 proposal 剩下相反的共同隐藏残差（另加真实 G）。全域 |c_i|≤.265330；在原真源态 J≤300 时映射另一侧 J≤488.253005<500，保护条件下例外概率≤2.447605e−10。真实截幅最大位移平方上端 .007488992。此非线性隐式映射的 Jacobian 可由逐块隐式线性化导出 determinant products，但一般**不等于1**。真实 R3 双相机确定性路径测试，包括超帽 J≈817 的逆映射，通过；无新随机轨迹。

## 2. 更简单且决定性的因果三角运输：所有117维直接力精确消失，Jacobian恒等于1

实际上不必进行第1节的隐式解，也不必支付经过隐式 map 的 Jacobian。设 X 是原正向16步中心状态路径，按原实际接受压缩保持块，记
```
c0=0,
c_{i+1}=c_i+h g_H(X_i) on accepted;
c_{i+1}=c_i on reject,
Z_i=X_i−c_i .
```
对已见 V 坐标和真实旗标恒等；隐藏坐标按时间是严格三角映射，自身对角块为 I，逆变换从 Z0 顺时递推 c。**任何 cap、任意非线性 f 均不改变这个单位 Jacobian**。原倒放 Q 使用该映射的倒序版，从末态逆时累积另一条 c'；两者同一个 Z 路径时恢复出 X_i^+=Z_i+c_i 和 X_i^−=Z_i+c'_i。原 P、Q 推前仍互为倒序，且电影边缘逐点相同，故 I_camera≤D(P*||Q*)。没有将保持状态的额外候选当连续自由变量。

在双方实际源态均处 J≤500 时，对每条已接受边 q_g 的真实 Gaussian 残差正好
```
r+ = (Z_j−Z_i)+h(G(X_i^+)−P_V f(X_i^+)),
r− = −(Z_j−Z_i)+h(G(X_j^−)−P_V f(X_j^−)).
```
所有117维源态**直接主动驱动力一次性消去**（没有把该力设零）。保护例外时只保留 f_H−g_H 的真实差。原门仍用真实 x^±，拒绝因子 r_g(x_i^+)/r_g(x_i^−)，制备仍是原 ρ。原初始正向 x0^+=Z0、倒向 xn^−=Zn，不引入另一个初态 Jacobian。以上是全局 actual latent comparison，不需要条件 Γ；两向 latent KL 尚未价完。

原力矩保护给：
- 当原实际17态 J≤350 且力范≤7.5，正向最大 shift≤.12；逆向递推 ||c'_i||≤(1+hL)||c'_j||+h(7.5+L*.12)，得 max c'≤.229683，相对≤.349683；逆向重建的真实梯度能量 J≤477.659913<500；
- 上述 good event 补集的真实概率≤7.283058e−10（旧 force p90 和 J 尾的偶权补全，TV 只付一次）；
- 原真路径正向 max shift²≤.016781986，重建逆向 max shift²≤.061568531，界由旧保护源态 J² 与确定全域 cap 移交，不用假独立。
A/B两台实际 Fourier 核的三组合格 deterministic paths 均核验残差直接 hidden f=0；超帽幅度仍精确可逆，不把真实 leftover f_H−g_H 删掉。缺点：因果 shift 平均比中点方案大。

参考比较的可用严格接口：给定历史的变换实际接受密度 a=qα，任取比较接受密度 b=q0β，保持**实际**拒绝未归一质量 r 并在源态整体归一。KL(K||K_ref)≤∫(b−a+a log(a/b))。若 q,q0 同协方差 Gaussian，令 Δμ 均值差，ΔL 为 log gate 差，则可将它上包为
```
||Δμ||²/(4h)+.5 E_q ΔL²
 +sqrt((exp(||Δμ||²/(2h))−1) E_q ΔL²).
```
证明是乘上 α≤1 的 Gaussian 广义 KL，真门与代理门的 log Bregman 余项，以及 (q0−q)(β−α) 交叉用 Cauchy；仅在真实 source 比较时用，不相减两个正反 KL。由此下一步可用协作方第五阶 Hermite gate 代理和上述真实变换直接建参考误差价；不得忽略保守漂移、拒绝归一或隐藏后验。

## 3. 中点保体积备选：成对 Fourier 仿射流

为同时减小两端 shift 和保持单位 Jacobian，构造自身 hidden conjugate pair 的逐块仿射动力：f_k=b+a conj(x_k)，b,a 只依赖补空间，a 来自(-k,2k)，2k域外时 a=0；零模是平移。实2×2生成元迹零，精确 affine flow determinant1。单独帽 b,a（不依赖该对）后仍同样成立。用回文 Strang 组合 Φ_h（从未改变原 q_g，只定义坐标映射），逆Φ_−h。令 c 在中央第56步所属的真实块为0，Δc_i=Φ_h(X_i)−X_i，沿实际接受分别向前和向后累计。给定 Z，中点两边分别可正向递推和利用 X_i=Φ_−h(Z_i+c_j) 逆时递推。两边都是三角，局部对角 Jacobian 要么 I 要么 DΦ（det1）。反放共用同一中点，保持所有相机值、真实旗标。

它只近似移除直接 Euler 力，**剩余 Φ_h(x)−x−h f_H(x) 必须支付**。真实 R3 deterministic 幅度28：A/B最大 shift约.04126，比因果幅度.0809小一半；最大每步直接力残差约1.11e−5（仅浮点 fixture）。尚待真实保护下的 splitting residual 与 cap 尾价格；不可把 Strang 精度声明成全局 gate 接受数。

## 4. 复算及结论
```
OPENBLAS_NUM_THREADS=1 python -B mh_all_hidden_nonlinear_transport.py
OPENBLAS_NUM_THREADS=1 python -B mh_all_hidden_causal_transport.py
OPENBLAS_NUM_THREADS=1 python -B mh_hidden_midpoint_volume_transport.py
python -B mh_all_hidden_nonlinear_transport_price.py /path/to/TIRG_Phase03_signed
```
全117联合 map 消除了奇平面和剩余 hidden block 需要逐次交换运输的困难；有精确无 Jacobian 的因果方案，也有更小位移的保体积中点版本可实际计价。下一步比较二者的**真实参考误差及条件投影**，不再扩大隐藏维数（已无未移除的直接主动坐标）。没有使用确认集或新物理轨迹。当前原 A/B 保护端点仍1771.561794/4825.668060 μnat，Gate D 未通过。
