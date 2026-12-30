# 夜间并行轮 11：最深窗真实慢候选的全概率隐藏重构与 Gaussian-fixed-point 机制反查

**Gate D OPEN。** 第一节是真实 original interacting M1 候选必要定理，第二/三节为明确界定的 Gaussian passive-base 弱源解析 benchmark（并给有限 R 小正 quartic 连续性）。不用 Gaussian 模型替代原 u=1、固定 a、原帧协议，零新增物理积分。用户所需三条线继续并行。

## Gate 1：真实 regular slow critical 候选，最深 τ≥−.234 的 J0 典型长窗恢复严格下界 .025

ROUND10 的 polynomial-rare J0 全轨迹认证仅到 −.2226。**但真 regular slow critical candidate 的绝对零模方差 S→0 是额外强条件**：在任意固定正质量事件/有界窗口权重下，E_*(q−m)²→0，故 `p=μ²` 在 limiting moments 精确成立。之前 deepest-window rare 失败 boxes 的 p−μ² 非零不可施加于此类候选的正质量 window subset；同样不能倒过来 claim arbitrary rare events 满足 p=μ²。

使用 ROUND10 的真实 path tilted shared-Fisher trace（或对正质量窗口权重直接用该证明，relative entropy 甚至 O(1)），原 J0 bound X≤6(t+D)−p/4, z≤6(t+D)+3p/4, Λ≤D+p/8。联合 score inequalities (C) 保持同一实际 score：
```
18 a g ≤ μ(p+18τ+3j)+sqrt([X−j+(p−μ²)/2] B_+).
```
本轮在正 μ 分支保留实际 slack d=X−j≥0，而非将其上包与正号项分开：
```
μ(p+18τ+3j) ≤ μ(18D+p/4−3d).
```
对于区间 |μ|∈[l,h]、u=(p_upper−l²)/2、d∈[0,dmax]，正分支 RHS≤h(18D+p_upper/4)+ max_d{sqrt(B_+(d+u))−3 l d}。最大点 d*=clip(B_+/(36 l²)−u,0,dmax)，l=0 取 dmax；完整有理外包。负 μ 保守沿用旧界。把 joint p interval 限定 p∈[l²,h²] 后只需对 μ 一维分区，其他全部原约束、不变真正 drift 和 cutoff。

在原 t=.234, `D=.030` 有严格 rational contradiction **66 boxes，最小 gap .021302901966654...>0**；D=.025、.020、.015 等均通过，D=.040/.050 失败保留。代码 `regular_J0.js` 与输出。用 D0=.030 的窗截断，选 d=.025：若任意大的固定 T 均存在一列 regular candidate 的 positive probability \bar J0≤.025（limsup_R probability>0），择这些 T，再取 R→∞；原加权 moment machinery 的条件得到保证，且 p=μ²。随后 T→∞，与精确证书矛盾。因此对足够大的每一个**固定** T，
```
P(T^-1∫_0^T J0 ds <= .025) -> 0
```
沿真 regular slow critical family，原最深 τ≥−.234。未证明在任意路径、任意 polynomial-rare events 下该深窗 bound，也没有统一 log-R horizon rate。反过来，真慢临界正质量轨迹不能利用频繁负 scalar restoring 来维持自身。

### 从正概率 decoder 推进到全概率 normalized causal hidden reconstruction

令 noiseless scalar copy u'=−(τ+A/6)u−u³/18+aG−C/18，由原 actual hidden eta path 决定；初态 u(-T)=m（确定的原真稳态均值）。原 q−u=E satisfies dE=−k(q,u,eta) E dt+sqrt(2/V)dW，且对任意 copy u，
 k=τ+A/6+(q²+qu+u²)/18≥J0=τ+A/6+q²/24。
所以好窗 ∫J0≥.025 T 上，初态误差被 e^(-.025T) 收缩。随机未来乘积核不能直接 Itô isometry；按 f62f4ce pathwise integration-by-parts 界，因 k≥−.234，积分噪声≤C_T sqrt(2/V) sup_{[−T,0]}|B−B_−T|，固定 T 的实际 Brownian 二阶矩有限。除 √S：
```
| (q(0)−u(0))/sqrt(S) | <= e^(-.025 T)|Z(-T)| + O_P(C_T/sqrt(χ))
```
在好窗。对每个 fixed T，坏窗概率→0，Z(-T) 方差1。于是任意误差阈值 ε>0 的 limsup_R failure probability ≤ const ε^-2 exp(-.05T)。让 T→∞ 后 0。可 diagonal choose T_R→∞（够慢）得基于真实整个 eta history、而不观察 q 的 estimator Zhat 收敛 **in probability on FULL mass**，不只是 ROUND04 在正质量 denominator event 上能解码。若标准化 Z 的更高矩一致，用裁剪 predictor/tanh 得 corresponding conditional MSE→0（未声称原未裁剪 q/V 微观速率）。信息方向：对任意固定 K quantile partition, Fano 下界趋 ln K，hidden history info 发散，且 full hidden path capacity 已由 ROUND08 严格上界 .5 logχ+C。仍不能排除这种全局 hidden feedback 真的存在；其上界/非零临界 ξ 需要另行证明。

## Gate 2：可独立复算的 Gaussian passive-base 原 B mixed statistic 有严格 finite-h 弱系数（机制 benchmark，不是实际 gate 结果）

原三角波矢 i=a=(1,0), j=(-1,-1), c=i−j。取 OU reference rates l_i=r+9,l_j=r+18,l_c=r+45, Gaussian independent coordinates variance S_i=D/l_i。对原主动 β=P|Dφ|²，三角实 cos 的一阶 quadratic coefficients B_i=27sqrt2、B_j=18sqrt2、B_c=−9sqrt2。它们在正向 (b^{[1]})；Gaussian weak log score triad coefficient D^-1 Bbar, Bbar=(l_i B_i+l_j B_j+l_c B_c)/(l_i+l_j+l_c)。当前 velocity first coefficient J_i=B_i−Bbar，逆 drift coefficient B_i−2J_i。定义
 U_i=e^(−l_i h)−1，
 K_i(h)=∫_0^h exp[−l_i(h−u)−(l_j+l_c)u] du
（j 同理交换 i,j）。在 OU passive-base perturbation 中原真实 mixed three-frame statistic Δ_h 的 weak first coefficient：
```
[drive] Δ_h = 2 S_c [ U_i J_j K_j S_i − U_j J_i K_i S_j ].
```
这是 Duhamel 扩展 + exact Gaussian Wick：joint stationary s1 correction 乘 U_i U_j 在交换后严格取消；forward and reverse 各自传播二次 source。其他 Fourier 项与这三 distinct coordinates expectation 零。Gaussian 不是实际 original u=1 stationary law，故不将此 coefficient 当真实 A/B 数据。

有 l_i<l_j, J_i>J_j>0, J_i/J_j≥1.5（r>0，Bbar≥0 且略小于 B_j）。由 u 与 h−u 配对，l_c>0 ⇒ K_i≥K_j。又 (1−e^-l_j h)/l_j 与 (1−e^-l_i h)/l_i 的比≥e^(-(l_j-l_i)h)。当 h=.004，1.5 e^(-.036)>1，故上式严格正（所有 r>0）。它核定了弱 Gaussian/reference 传播不会自动消掉 B 三角信号；正号在实际 u=1 或有限 a 并不由此推出。真实 fixed drive 的 all-cutoff positive mixed derivative 已由 ROUND10 证明，**现欠的是 interacting actual 的同等 finite-lag denominator/covariance estimate**，不是 Gaussian benchmark。原 R3 同盒 conditional PASS 保持不变。

## Gate 3：共同二模 pure bare J² 在 Gaussian-fixed-point perturbative limit 已在四次强度层非零

ROUND02 严格证明原 u=1 R3/R4 真实 interacting passive-base 的 shared marginal tail 中 J² 竞争存在，未判最低 moment degree。这里独立计算 Gaussian 弱源 Poisson coefficients，判定共享四次 intensity sector 在 Gaussian limit 已不被对称性禁止。

用复 Fourier z_p（z_-p=conjugate z_p，E|z_p|²=D/l_p；两实单位坐标 z=(x+iy)/sqrt2），pure V_J,k=−sum_(p+q=k)(K_p+K_q) z_p z_q，l_p=r+K_p。对任意无重复相反的三角 p+q+r=0，Gaussian score monomial coefficient
 s_T=−2[ l_r(K_p+K_q)+l_q(K_p+K_r)+l_p(K_q+K_r)]/[D(l_p+l_q+l_r)]。
因为 source div_μ V cubic 部分 −V·∇U/D，OU 三角 eigenvalue −sum l。生成源 first current 的 k leg coefficient
 J_k=−2(K_p+K_q)−D s_T。
div V linear 与 Hermite lower-degree score 只产生多项式的 lower-degree current，不影响下面 s_a s_b 交叉三次 coefficient。两 shared wavevectors a=(1,0), b=(1,1) independent，故它们之间只由 hidden triangles h=a+b、a−b、zero 产生 cross cubic z_a |z_b|² 与 z_b |z_a|²（2a/2b only self）。Gaussian passive hidden independent, projected second current = E[s j_1|shared]−D ∇_shared E[q2|shared]；后者是梯度，cross coefficients difference zero。对 nonzero hidden h，Wick contraction E z_h z_-h=D/l_h 给 cross-coefficient difference
 −4 T_h (K_a−K_b)/[(l_a+l_b+l_h) l_h]，
 T_h=l_h(K_a+K_b)+l_b(K_a+K_h)+l_a(K_b+K_h).
zero hidden q 的 two distinct triads {0,a,-a} 与 {0,b,-b} 给额外差 8 K_a K_b(l_a−l_b)/[(l_0+2l_a)(l_0+2l_b)]。完整零模项保留，不用删除 q 假造正号。

写 K_a=k, K_b=2k, K_{a+b}=5k, K_{a−b}=k, r=μ k, μ>0，则 cross coefficient difference
```
C_ab−C_ba = k [ 8(8μ+17)/((3μ+8)(μ+5))
  +8(4μ+5)/((3μ+4)(μ+1))
  −16/((3μ+2)(3μ+4)) ] >0 .
```
严格性：第二项已经压过负零模项，因 (4μ+5)(3μ+2)−2(μ+1)=12μ²+21μ+8>0。第三 mode hidden 与 full actual A 无关，真正共同两模。该 projected weak current radial、degree≤3（每一 score/j monomial 至少含 hidden leg，条件 contraction 至多 degree3），stationarity Gaussian radial divergence free 逐项约束迫使
 j_a=C_ab z_a(s_b−S_b), j_b=C_ba z_b(s_a−S_a),
 C_ab/S_a + C_ba/S_b=0。
自三次项必零（否则出现不可抵消 s_a² 或 s_b²）；常数 radial 由上式固定。因此实际 second-order Gaussian-base weak stationary intensity slope
 [g²] d/dh (E s_a(0)s_b(h)−E s_b(0)s_a(h))|_0=4 C_ba S_a² S_b≠0。
这里是**最小四次 intensity sector 的真实非零 Poisson coefficient in Gaussian reference**，不仅 tail vanishing order。对于 r>0 fixed finite cutoff，取 quartic u→0^+ 的真实 passive base：uniform strong convexity r、uniform polynomial moments 与 spectral gap，使 polynomial s0 作为 test 的 Poisson residual O(u)；contractive tangent/coupling 给 uniform Lp gradient and score convergence，q2 同理由 j_1·∇s1 的收敛、Poisson coercivity。因此该非零 weak intensity coefficient 保持到某个充分小正 u。不能由此外推原 u=1 的最低 degree，更不能声称 fixed physical drive 或 3D Wilson-Fisher 系数等于 Gaussian。

这是与 ROUND01 shared-sector obstruction 结合的**受控 near-Gaussian theory-level 竞争机制**：纯 J² × shared quartic 并无对称性保护。若要在 d=3 actual fixed point 排除它，必须独立证明非平凡重整化/传播导致真正 cross-scale suppression，不能按 charge selection 直接赋予 A 的 Jp 主导。原 freeze raw detector 与独立 z 条件仍照原 roadmap。三关继续 OPEN。