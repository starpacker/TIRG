# 原模型低模不可逆流的优化静态 Fisher 上界

衔接 ad5f9bc 的实际一状态漂移曲率恒等式。这里将此前仅有的常数 O(D) 的 directional score bound 改成由实际同一批静态快照测得的 **显式最优确定性时间控制常数**。不改变任何物理协议，不需要新增时间箭头数据。本次仅推导与确定性多项式算术核对，尚未采集新驻态数据。

## 1. 精确有限箱定理

实际平稳 SDE dX=b(X)dt+√(2D)dW。真实 stationary score s=∇logρ，v=b−Ds。取物理单位实 Fourier 坐标 e_i。设
\[
B_i=E_ρ b_i^2,\quad S_i=E_ρ[(Db)_{ii}],\quad G_i=E_ρ\|Db\, e_i\|^2,\quad a_i=\sqrt{G_i}.
\]
在实际多项式漂移的已建立矩和可积性下，考虑任意确定性绝对连续 h(0)=0,h(T)=1：
\[
u_t=\frac{h'(t)e_i-h(t) Db(X_t)e_i}{\sqrt{2D}}.
\]
沿适应控制的 Malliavin 初值方向为零、终点方向恰为 e_i。由适应积分分部和条件 Jensen，真实终点 directional score 的 Fisher 满足
\[
D I_i\le\tfrac12\int_0^T(h'^2+G_i h^2-2 S_i hh')dt
=\tfrac12[\int_0^T(h'^2+a_i^2 h^2)dt-S_i].
\]
取 h(t)=sinh(a_i t)/sinh(a_i T)，a_i=0 的极限为 t/T。这是固定方向内的变分最小值，有限 T 得到 a_i coth(a_i T)。驻态允许任意 T，令 T→∞（不改变观测电影长度或物理协议）：
\[
\boxed{D I_i\le(a_i-S_i)/2.}
\]
没有用被动高模的凸性近似，也没有给真实 reverse drift 无依据的导数界。只使用真实 forward b 的 Jacobian 和 ρ 的静态平均。若 e_i 是任意确定单位向量亦成立；无需估计高维真实 score。

又 E[b_i s_i]=−S_i，所以
\[
E v_i^2=B_i+2D S_i+D^2 I_i,
\qquad
\boxed{E v_i^2/D\le B_i/D+(3S_i+\sqrt{G_i})/2.}
\]
同一静态样本可同时测 B_i, G_i, S_i。不再需要未知 Malliavin 常数。若各方向的右端经过有限步、burn、统计和算术严格认证，即是真实 current 的可验证上界。仅点估计负值表示误差或假设核对问题，不能裁为零声称认证。对于线性可逆 OU b_i=−κ_i x_i，各项 B_i/D=κ_i,S_i=−κ_i,√G_i=κ_i，右侧为零且精确。旋转二维 OU b=(-κI+ωJ)x 时，真实 E v_i²/D=ω²/κ，上端为 ω²/κ+(√(κ²+ω²)−κ)/2，严格不会错误地把实际环流判为零。

## 2. 真实 Fourier Jacobian 及物理归一

冻结模型的工程坐标 X=√κ φ、t_phys=κ² t_eff、D_phys=κ^{-3}，κ=R/3。对复 Fourier 输入 p 和输出 q，原始未 tamed 连续漂移的精确 Jacobian（工程波数 k_p=3p）：
\[
J_{qp}=-(K_p+r)\delta_{qp}-\tfrac u2(X^2)_{q-p}-2g(k_{q-p}\cdot k_p)X_{q-p}.
\]
X_{q-p}=0 若在截断外，但 (X²)_{q-p} **不能**同样置零，因为其支撑达 2R。cos / sin 的实单位方向由复方向 ±p 组合。利用 ρ 平移对称，S_eff=−K_p−r−u E||X||²/2；确定输入方向的 cos/sin 迹平均在每一快照已精确成立。单位白化实际噪声方差 σ_eff² 与复圆对称坐标的 E|noise|² 相同，因为物理实单位 Fourier 坐标为 √2 Re/Im。 
\[
\begin{split}
B_{phys}/D &= B_{eff}/κ²,\quad S_{phys}=S_{eff}/κ²,\quad a_{phys}=\sqrt{G_{eff}}/κ²,\\
E v_{phys,i}²/D &\le κ^{-2}[B_{eff}+(3S_{eff}+\sqrt{G_{eff}})/2],\\
E v_{phys,i}²/σ_{phys,i}² &\le κ^{-4}σ_{eff,i}^{-2}[B_{eff}+(3S_{eff}+\sqrt{G_{eff}})/2],\\
C''_{white,i}(0)&= κ^{-4}σ_{eff,i}^{-2}(-2S_{eff}-B_{eff}).
\end{split}
\]
上端源仍需后续传播的实际隐藏/中间时间谱；即使低模点估计很小，也不是 θ>0 或 Gate D。

确定性数值审计：使用真实 Fourier 截断 R3/4/5、冻结参数，在预设非驻态人工多项式测试向量上比较每个低 shell 实方向 Jacobian 与中心差分。126 个方向最大绝对差 4.362624013729344e-10；cos/sin 对角迹平均最大误差 8.881784197001252e-16。零驻态轨迹、零 camera acquisition。

## 3. 前瞻性固定预算（等待用户对此轮的授权，当前无调用）

冻结来源为 R3_static_camera_202612270793.json、R4...0794、R5...0795，保持 r,H, g, u, noise, cutoff：
| R | r_eff | H_eff | 独立 roots |
|---|---:|---:|---|
|3|1.4523611275675177|-2.2997887474011196|202612271131, 202612271132|
|4|-0.0783919686473071|-4.119815818836193|202612271141, 202612271142|
|5|-1.9815948315247183|-7.704731877169397|202612271151, 202612271152|

每 root 4 独立链，初态沿用 FieldStrang 既有对称 +/- 初始化；同一 Brownian 对 coarse/fine h=.004/.002，burn=6.0，sample=6.0，独立 root 之间不同 RNG。固定每 .04 工程时间留一组静态全场快照 150/链，共 6 roots × 2 levels × 4 chains ×150 =7200 静态快照。上限每 root 3000 coarse+6000 fine 每链，6 roots 共216000 chain-step；不依观察结果重选 seed、参数、扩大预算。快照在最终保存前按链固定独立置换，不保存电影顺序、不进行方向检验。按每个完整 root 保留 SHA256 原始档；started 标记与 500-step partial receipt 防止断线后盲目重复，若中断则如实保留终态，不自动重跑。仅估计真实未 tamed 连续漂移的 B,G,S、cos/sin 方向、三个 shell/camera 子集、独立链 jackknife SE、common-noise paired coarse/fine 差。原始物理 R6 留出不动；零新箭头/确认集。
 
脚本 static_drift_moment_diagnostic.py 的 --check 只作确定性代数 FD，不运行物理；--run-approved 不是用户授权本身，在明确所有者同意独立静态漂移诊断前不得调用。报告所有已冻结主统计，不从点估计推断连续真实 invariant 上端或 asymptotic power。若没有用户批准，继续数学，不采集。
