# 夜间并行轮 04：精确非线性隐藏历史反演、可见模源量级分离、实际相机竞争条件

**Gate D OPEN。** 原零外场、原真实固定驱动三维模型、原时间和读出。无新增物理轨迹/积分/confirmation。本轮改进 fa963cd 的线性隐藏解码：用完整原三次漂移进行有严格逆 Lipschitz 的非线性反演，消除线性化遗留的 S 次方损失；同时指出有限相机模为何不能直接承担宏观恢复力反馈，并给出两相机真正时反系数与原时钟结合的定量充分比较条件。

## Gate 1：真实慢临界候选的无 Taylor 余项隐藏历史解码

原实际零模 q 方程
```
b_q(q,eta)= -tau*q - q³/18 - q*||eta||²/6 - <eta³>/18 + a*||D eta||²,
dq=b_q ds+sqrt(2/V)dW.
```
m=Eq,S=Var(q),χ=VS,Z=(q−m)/sqrt(S)。任意真实物理窗口 [0,T]，只用其余模式 eta，形成两个实际经验时间平均
 A_T=avg ||eta||²， B_T=avg(a||D eta||²−<eta³>/18)。
定义完整三次多项式（在 eta 真实历史上求值，不是钳制 simulator）：
```
p_T(x)=tau*x+x³/18+A_T*x/6−B_T .
```
它正是负的原 q 漂移在 q=x 固定后的时间平均。令 `E_T={p_T'(m)=tau+A_T/6+m²/6≥.049}`。在正则慢临界候选、深质量窗 tau≥−.234，既有真实 Λ_f≥.098 对每个固定正质量 Lipschitz 慢切片成立。轮03独立 Abel 时钟 m_q(T)（区别平均 m=Eq）有
 E|Z_t−Z_0|²≤5(1−m_q(T)), 0≤t≤T。
只要 m_q(T)→1，这保证初始 f(Z0) 与当前 f(Z_t) 的 weighted moment 差一致 o(1)，对增长 T 也成立（f bounded Lipschitz、真实全局二阶矩）。q²−m² 的期望绝对差 O(sqrt S)，故
 E_f p_T'(m)≥.098+o(1), E_f (p_T'(m))²≤C_f。
Cauchy 给真实 P_f(E_T)≥c_f>0；明确不是断言逐路径均正。

取固定小 r>0，根据原 uniform |m|≤M 选 (2M+r)r/6≤.0245。E_T 上 p_T' 在 [m−r,m+r] 至少 .0245。给定 A_T,B_T，定义 qhat_T：在该区间找 p_T(x)=0 的唯一根，若无根则选最小 |p_T| 的区间端点。在 E_T 外任意输出 m。由精确逆 Lipschitz，对 |q0−m|≤r，
```
|qhat_T−q0| ≤ |p_T(q0)|/.0245 .
```
该事件外概率≤S/r²，没有引入近似线性分母。

p_T(q0) 与真实 b average 的差严格由 finite secant 给出，绝无 Taylor 余项：
```
−p_T(q0)= avg b_q(q_t,eta_t)
       + avg[(q_t−q0) L_t^sec],
L_t^sec=tau+||eta_t||²/6+(q_t²+q_t q0+q0²)/18.
```
真实 global moment 给 (E|L_t^sec|²)^1/2≤C 统一。正向 SDE 给 avg b_q=(q_T−q_0)/T−sqrt(2/V)W_T/T。故 Cauchy、Abel variogram 和 bounded f 倾斜给
```
E_f |p_T(q0)|/sqrt S <= C_f e_R(T),
e_R(T)=(1+1/T) sqrt(1−m_q(T)) + (χ T)^(-1/2).       (1)
```
关键改进：旧 fa963cd 用 L0 代替完整 L 导致需要 q² Taylor 差，此处**没有额外 sqrt S 或 S^(1/6) 的解码误差**。不需瞬时隐藏力方差 O(1/V)、高噪声独立性、或未知的 derivative growth。物理 T 可固定也可依真实 Abel 时钟改变。

### 量化信息必要性

在上述 e_R(T)→0、S→0 下，取 δ_R=sqrt(e_R(T))（常数可吸收）。E_T∧|q0−m|≤r 上 Markov 给真实联合事件
 {E_T, |(qhat_T−m)/sqrt S−Z0|≤δ_R}
的 liminf 概率≥c_f>0。分离法 P_Z x P_(A_T,B_T) 中概率≤s_{f,R}(δ_R)=sup_z P_f(|Z0−z|≤δ_R)。二元 KL 给
```
I_f(Z0 ; A_T,B_T) ≥ (c_f/2) log(1/s_{f,R}(δ_R)) − log2
```
足够大 R。TV 收敛到非原子密度已足以使其发散；若额外有实际标准化统一密度上界，则 s≤2Cδ_R，I≥(c_f/4)log(1/e_R)−C。若只掌握 TV error ζ_R 与极限小球 modulus，保留实际 s≤s_limit+2ζ_R，绝不假定速率。

因此 genuine slow criticality 要求**仅两个真实隐藏时间平均量**便携带越来越高分辨率的 q 信息。不是整个巨大 hidden space 任意 mutual info 发散就算满足；这是确定的、可审计的 force statistic sufficiency 要求。要排除候选，可直接证该两量的实际 q 信息有界，或其实际 conditional shift/lowpass variance 不足。尚未拿到真实总体上界，Gate1 OPEN。

## Gate 3：物理时钟给隐藏解码速率，独立于人为帧距

若同一真正 critical family 上独立证得 χ~R^p,p>0、Abel T_q~R^z,z>0，且在 1≤T≪T_q 的 physical window 有实际 m_q 的近时标控制
 1−m_q(T)≤C(T/T_q)^γ, γ>0，
则 (1) 以 T=R^α、0≤α<z 给 e_R=O(R^-k)，k=min{γ(z−α)/2,(p+α)/2}。相应最优 α=max{0,(γz−p)/(γ+1)}，k=γz/2 若 γz≤p，否则 γ(z+p)/[2(γ+1)]。在真实标准化密度一致有界的附加条件下，隐藏两量的互信息有严格对数增长下界 ≥(c_f k/4) log R−C。**这不是用理论时标替代实际时标**，而是一条实际动力学 scaling 成立时必须同时出现的隐藏信息增长定律；若独立证明隐藏信息仅 O(1)，则不能共存。若 γ、z 或 density bound 只有猜测，持守无速率下界。不把它宣传为 Jp 主导或 Gate D PASS。

## Gate 2：B 的可见三模不是宏观恢复反馈的直接来源

原共同 a,b 征象保持实际 camera geometry。考虑 eta_C=投影到某个相机的 3 对 Fourier mode；仅就原隐藏力多项式的**直接可见项**定义
```
A_C=||eta_C||², G_C=||D eta_C||², C_C=<eta_C³>,
H_C=a G_C−C_C/18−m A_C/6 .
```
原相机 charge 选择：shared 与 A 的 C_C 恒等为零（逐个场 realization，无统计假设）；B 的非零 triad 项恰为 C_B=12 Re(z_a z_b conjugate(z_cB))，采用正负复 Fourier 系数 z（实正交坐标相应固定归一化）。这只描述 explicit polynomial，**不能替代实际 conditional H_m|camera**，后者还有众多 cross-hidden 项。

若 genuine critical family 固定测量的有限个 soft modes 方差≤C S，标准化三阶矩有界，则 E A_C=O(S)、E G_C=O(R^-2 S)、E|C_C|=O(S^(3/2))。因 m 一致有界，
 E|H_C|/sqrt S=O(sqrt S)→0。
任意物理时间平均亦一致，直接 camera mode 贡献无法支付轮03证明所必需的 O(sqrt S) hidden restoring force。在原真临界极限，B 三模可有时间方向信息，但它若预测宏观反馈必借助与不可见模的关联/动态历史，而不是直接三模 cubic 供热。不能反推 B 不携带信息（缩放后统计仍可相关），也不能用此式宣称 B 优势。

还可得精确的有限读出信息瓶颈：原独立 Gaussian detector whitened finite movie U+N，任何 q history label 的 mutual info
 I(Z0;U+N)≤I(U;U+N)≤ E||U||²/2，
第二步用 Gaussian 条件相对标准 noise KL 的总平均。若实际固定有限 movie whitened signal variance bounded（通常 shrinking raw detector 中 O(epsilon²)），则该上界有界，不可能成为上述发散隐藏统计 (A_T,B_T) 关于 Z0 的充分统计量。这并不否认有限电影辨认时间箭头；区分真实恢复力信息和观测 irreversibility。

### 真实条件排序的可检验充分尺度条件

用 ROUND_01 conditional Hermite、ROUND_03 physical current bound。令原实际 normalized B cubic reversal tensor size b_3=||M_3(X_B)||，epsilon 为真实 raw whitening 缩小幅度，d_A 为原冻结 physical frame separation 的真实方向 variogram 上界，d_shared≤d_A。对 arbitrary fixed m≥4，centering remainder 为 O(epsilon^(m+1))：
```
sqrt(2 Δ_B) >= [(1−o(1)) epsilon³ b_3/sqrt(6) − C epsilon^6 d_shared − C epsilon^(m+1)]_+ ,
Δ_A <= C epsilon^8 d_A² + C epsilon^(2m+2) .
```
前式 B cubic 完全 extra（shared 三阶恒零），共同 d_S 从四阶起且有 physical d_shared；后一式 Δ_A≤I_A。若 actual b_3>>epsilon*d_A，且 epsilon^m remainder 可取严格小于该量（例如 b_3 polynomial nonzero），则 genuine family 有 Δ_B≫Δ_A ⇒ strict I_A<I_B。若 actual b_3~R^-β、d_A=O(R^-δ)、epsilon~R^-eta_stat/2，则充分条件 β<eta_stat/2+δ。给出 θ_B≤3eta_stat+2β，θ_A≥4eta_stat+2δ，故 strict positive difference 下界 eta_stat+2(δ−β)。条件中 actual B cubic lower 及 A variogram rate 就是当前两条需独立付的证明，不能从允许的 charge 或 R3/R4 weak-tail nonzero 直接推出，亦不把 detector eta 当物理机制。若没有该充分条件，并不自动否定 I_A<I_B。

**验收仍 OPEN**：此次收紧真正慢临界 hidden decoder 的 quantitative requirement，分离可见有限 mode 与宏观恢复力的真实量级，并明确最小的跨尺度 A/B sufficient comparison。真实第一关存在/排除、固定帧距 B cubic/A 上界跨 scale power、共享 J² 竞争和两真实物理指数仍未证明。