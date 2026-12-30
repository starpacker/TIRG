# 夜间并行轮 14：独立时形的真实联合 Fisher 门槛 >.0346；固定相机 posterior-noise 有号验收恒等式

**Gate D OPEN。** 本轮仅 deterministic analytic proof/replay，无新增物理积分。原模型、冻结五帧、实际驱动、确认集均不改。

## Gate 1 — q 与 full affine response 的独立时间形状

ROUND12/13 使用同一 ramp；q 恢复慢，full radial 变化快，共用 ramp 对 score 预算并不最优。在原实际 stationary path 上应用同一个 affine/time-change map，但取 **独立** smooth ramps θ0,θ1：dδ=δα θ0 e0, cδ=1+δλ θ1, rδ'=cδ^-2。两者起点0终点1，原 noise covariance 保持，terminal affine score 仍为 α s_q+λ R_N。Extra drift 的一阶适应 kernel 为
```
u=α(θ0' V0−θ0 D0)+λ(θ1' V1−θ1 D1),
V0=e0,V1=X,D0=Db e0,D1=b+Db X.
```
用 ROUND12 同一个真实 regular slow slice 加权 terminal Jensen、初态加权 Itô 等距，再 fixed T→∞。分别取 θ_i(t)=sinh(k_i t)/sinh(k_i T)，k_i>0，极限在终时向过去为 exp(−k_i u)。定义 Aij=E_f<V_i,V_j>, Bij=E_f<D_i,D_j>, Cij=−E_f<V_i,D_j>。精确计算指数积分：
```
Kij(k_i,k_j)=(k_i k_j Aij+Bij+k_i Cij+k_j Cji)/(2(k_i+k_j)).
D_force ≥ (α Λ+λ(a G−2τm))² /
           (α² K00+2αλ K01+λ² K11).
```
其中非对称 C 不可误用 symmetric average：由真实 mean E_f X³=18aG−18τm，
C01=aG−2τm, C10=3aG−2τm，平均是 ROUND12 的 2aG−2τm；对角及 B 使用相同 actual moment identities。k0=k1 退回 shared ramp，分别选 k0≈sqrt(B00/A00), k1≈sqrt(B11/A11) 显著改善实际联合 score。对有限 rational boxes，选择 rates 与 λ 只负责找方向；验收仍逐盒 exact outward BigInt 用真实 K00/K01/K11 upper 与 numerator absolute lower，不把拟合方向当证据。对 λ 正/负使用 K01 对应端点；严格排除式是 numerator²>D0*upper cost。

另保留共享实际 trace 约束进行多权重 dual。原 J≥∫1/i(k), G≥∫w/i(k), w=|k|², ∫i≤B,i≤C(k)。于是 J+cG≥∫ min_{0<i≤C}[(1+cw)/i+μ i]−μB，对任意 c,μ>0。取 c=1,2,4,8，μ=.014+c*.013，用 outward spectral cell 下端与 G 上端可回推更强的 J lower。该 dual 与原独立 J/G lower 同时保留，并非把两次独立最优分布等同。

| exact interval version | D_force 假设上界 | verdict |
|---|---:|---|
|512 cells, independent ramps | .0344 | excluded (3938 boxes, depth 41) |
|512 cells | .0346 | not excluded |
|1024 cells, finer outward quantization + joint spectral dual | **.0346** | **excluded** (1416 boxes, depth 34) |
|1024 cells | .0348 | not excluded |
|1024 cells | .03553 | not excluded |

附两版 code 与完整正负记录。最后证书 284 个 separate-affine-opt pruning，同一真实 mass range [−.234,0]、Λ≥.098、J0>.025、ROUND12 actual moment caps。不含任何新物理采样。严格 necessary D_force>.0346，比上轮 .0332 增加 4.22%，比旧 .0307025683 增加 12.69%。与 R5 deep heldout nominal .03553 仅差 .00093，但后者仍非 actual population asymptotic upper；即使门槛继续超过该名义值，也不允许据此宣布无临界点。真实固定驱动 criticality/ξ 和 restoring 仍 OPEN。

## Gate 2 — 精确条件 posterior-noise 而不以局部弱 curl 代替 fixed five-frame

在原同一真实物理 steady law、原五帧固定物理 lag 下，记 S 为原 noisy shared a,b 全历史，Z_C 为 C 相机额外一模的完整五帧潜在信号，按原 detector covariance whitening（实/虚所有帧）。P 为 forward，Q 为 time reversal。保持 S 的原噪声不动，只对 extra channel 加 Gaussian noise sqrt(t) G，原冻结 t=1；t≥1 仅数学连续插值，非实验修改。于是
```
Δ_C(t) = I_C(t)−I_S
       = E_{s∼P_S} KL(μ_s*G_t || ν_s*G_t),
μ_s=law_P(Z_C|S=s), ν_s=law_Q(Z_C|S=s).
ν_s = reversal_# μ_{reversal(s)}.
```
Reverse noise law 同 forward，故最后一行完全精确，不需假设 reverse 物理 simulator。对每个 s 两密度同走 heat equation ∂_t p=(1/2)Δp；积分分部给 relative de Bruijn derivative −(1/2) E_p||∇log(p/q)||²。Gaussian score identity ∇log p=(posterior mean−y)/t。因此定义
```
M_C(t)=E_{s∼P_S,y∼μ_s*G_t}
      || E_{μ_s}[Z_C|y]−E_{ν_s}[Z_C|y] ||² .
Δ_C(1) = (1/2)∫_1^∞ M_C(t)/t² dt.
```
严格性：每个 conditional 有有限二阶矩 a.e.，任意 latent coupling 经联合凸性给 KL(μ*G_t||ν*G_t)≤W2²(μ,ν)/(2t)→0；在 ∆(1)<∞ 的 actual forward weighting 下用 data-processing domination 令 t→∞，非负积分 Tonelli。无需假定总体 weighted W2 finite 才成立恒等式（若要使用下述显式 tail upper 则需要）。

设 W_C=E_{P_S} W2²(μ_s,ν_s)（或用任何可证 coupling cost upper）。对任一有限 T>1 得真区间
```
L(T)=.5∫_1^T (M_B(t)−M_A(t))/t² dt,
L(T)−W_A/(2T) ≤ I_B(1)−I_A(1) ≤ L(T)+W_B/(2T).
```
这是独立于 path timestep 的固定五帧 **条件均值双向有号证书**，只剩 actual posterior recovery（与 forward movie 的 reversed shared 条件）和 tail transport 常数。可用已归档轨迹/严格 bound，不需要增加物理积分。单纯 instantaneous score 或预测状态质量不足以填入 M；必须真实 forward/reverse posterior mismatch。现未得到跨 R 的 M/W 数值界；原 R3 conditional ordering unchanged。

## Gate 3 — 将 detector 自身引入的指数严格与物理时钟/临界标度区分

同一 heat-flow proof 也适用于全部相机通道共同 whitening 的 latent law（此时不要将 shared Δ 的额外 noise-only 导数直接用于全通道）。对固定 R、同一 frozen physical latent movie、全通道匹配噪声 t，
```
κ_C(t)=−∂ log I_C(t)/∂ log t
      = E_{P_t}||posterior_P−posterior_Q||² /(2 t I_C(t)) ≥0.
log I_C(t_b)−log I_C(t_a)=−∫_{t_a}^{t_b} κ_C(t) d log t.
```
只要 I_C>0 这就是 finite-R exact detector correction（若 I=0 则不可取 log）。因此比较 R 族固定 raw detector 与等 **normalized** detector budget 时，可以将实际 noise-dependent attenuation 作为精确定积分独立结算。若在充分均匀 tail/derivative 控制下真 leading antisymmetric tensor rank d 使 I_C(t)~c_C t^-d，κ_C→d；在 raw signal ε∼R^-η/2、t=ε^-2 时 detector contribution 为 d η，A4/B3 的条件差为 η，而 physical Jp/J² 竞争与 clock (hR²/Tξ) 另算。对真实 A/B 没有证据说明实际 frozen fixed-physical-drive 的 leading coefficient、t uniform derivative、或二者 actual positive exponents 已成立，故此 identity 是消除 detector confound 的验收工具，不是物理 Gate PASS。尤其 shared extra-only conditional heat flow 与 all-channel heat flow 不得混算。

三个关仍 OPEN；本轮无确认解封、无新物理积分、无协议修改。下一步继续 actual q force variance population bound（当前 floor 已 .0346）、真实 fixed-gap 条件 posterior mismatch 与实际 independent clock。
