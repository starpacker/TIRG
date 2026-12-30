# 夜间并行轮 26：实际条件高场相对 clamped 参考的 Fisher/EPR 正分解；冻结电影的因果条件证书

**Gate D OPEN。** 原模型、原固定驱动、原读出、原确认集均未改动。零新增物理积分。将前几轮关于高背景条件 law 的关键欠账，从“也许有隐藏关联”变成带有临界规模的实际熵转移两分支。并给出原 A/B 无需比较两个全电影大 KL 的逐帧条件排序证书。

## Gate 1：真实条件隐态的偏差可以由严格的高场参考熵统一量化

使用原 Galerkin ball、V=R^3、固定 a=.18 sqrt(3)、τ≥−.234。以下 P_L,P_H 是**分析分解**，不改变模拟器或协议。有意选择 L 为整数立方体 |k_i|≤.35R，H 为原球内剩余模式；H 各 |k/R|≥.35，L 完全包含在原球内。与旧球形分解相比，立方体低投影在 L4 上一致有界，不需冒用锐球 multiplier。原 826822c 高场共同 metric 证明只用高最小 |k|、原带限乘积与 P_H 自伴且和 K 交换，故任意如此 H 子集同样有 .76I≤M≤I 与 κ_H≥.579576645。旧球形正生成场数值**不能**自动迁移到本立方体参考；此处只用共同 metric，无此数值假设。

记 X=ℓ+y，ℓ=P_L X（含 q），y=P_H X。真实 invariant density ρ 的条件高律为 μ_ℓ，低边际 μ_L。对每个**冻结确定性** ℓ，定义 ν_ℓ 为原高方程 dy=P_H b(ℓ+y)dt+sqrt(2/V)dW_H 的真 stationary density（实际相互作用、原 active term，并非 Gaussian/passive）。在实际原模型中 ℓ 是随时间演化的；不要以 ν_ℓ 冒充 μ_ℓ。

### 1A. 对任意固定 ℓ 的 uniform Gaussian-input T2 / log-Sobolev

同高噪声 Cameron–Martin shift u 改变的 pullback endpoint，metric 收缩给
  ||Δy(0)||₂ ≤ sqrt(2/(.76 V)) ∫_{−∞}^0 exp(κ_H s)||u(s)||ds
                  ≤ sqrt(C_H/V)||u||_{L²(time,H)}, C_H=1/(.76κ_H)<2.271.
此常数完全独立 ℓ 及 R。可先在 [-T,0] 固定初态建立 Gaussian Hilbert 输入 Lipschitz 推前的 T2 和 LSI，再以高收缩令 T→∞。Gaussian T2 通过 transport coupling 推前，Gaussian LSI 通过链式噪声导数推前；所有不等式保持同样常数。所以在任意有限 R，每个 ℓ：
  W₂²(μ_ℓ,ν_ℓ) ≤ (2C_H/V) D_ℓ,
  D_ℓ=D(μ_ℓ||ν_ℓ) ≤ (C_H/(2V)) I_ℓ,
  I_ℓ=E_{μ_ℓ}||∇_y log(dμ_ℓ/dν_ℓ)||².
原实际高条件 law 无需高 Poincare；T2/LSI 是**参考** ν_ℓ 的性质。若条件 entropy/Fisher 无穷，适用扩展值，后述实际有限 R 多项式 tail 和椭圆局域 score 估计可以支付。

### 1B. 原实际 conditional force mismatch 的熵界，连中间波的低背景也纳入

零模力
  F(ℓ,y)=a||D(ℓ+y)||²−τq−∫(ℓ+y)³/18=b_q.
定义实际条件均值 G(ℓ)=Eμ_ℓ F，clamped mean B(ℓ)=Eν_ℓ F。令
  M_ℓ=1+Eμ_ℓ ∫|ℓ+y|⁴+Eν_ℓ ∫|ℓ+y|⁴.
同 ℓ 的 transport coupling，沿两高态的线段对 F 微分：
  ∥∇_y F∥₂≤2|a|∥K y∥₂+(1/6)∥X∥₄²
             ≤2|a|∥X∥₂+(1/6)∥X∥₄².
Jensen/Hölder 及边际四阶矩得到
  |G(ℓ)−B(ℓ)|² ≤ C M_ℓ W₂²(μ_ℓ,ν_ℓ)
                   ≤ C M_ℓ D_ℓ/V.                         (1)
C 与 R、ℓ 无关。这里用全 conditional laws，不是仅小软模、不是确定性低历史、不是拟合 covariance。

**M 的无权总体上界确实可支付。** 原实际 E∫X⁴<59.38（ROUND12）。对 ν_ℓ 高态的 stationary radial energy，正交性 ∥y∥₂≤∥X∥₂，Itô
  0=n_H−9E∥Dy∥²−τE∥y∥²−E∫yX³/18+aE∫y|DX|² .
点态 Young ℓ X³≤(1/2)|X|⁴+(27/32)|ℓ|⁴。ROUND12 的原带限乘积 W≤9 A_grad 与 Hölder 给 ∥DX∥₄²≤9∥X∥₄²。故 active term ≤9|a| Q^(3/4)、负质量≤.234 Q^(1/2)，Q=∫X⁴；两次 Young 吸收到 Q/72+有限常数。n_H≤n<4.189（或对有限微小格盒取统一有限上限）。因此
  Eν_ℓ ∫X⁴ ≤ C(1+∫ℓ⁴).
有限 R 可先 localization 处理 stationary moments。

为避免原锐球低投影 L4 假设，现用上述立方体。自包含地说明其 uniform L4：在 1D 对零均值实 trig polynomial f，f+iHf 仅正频，∫(f+iHf)^4=0；实部给 ∥Hf∥₄⁴≤6 ∥f∥₄²∥Hf∥₄²，故 H 的 L4 范数≤sqrt6。去均值与复数拆分只改变常数。正频投影由 I+iH 与均值项组成，任意整数区间投影是两个 modulated 半轴 projection 之差，故 L4 范数独立区间长度。对三轴逐个 Fubini 即得立方体 projector 的一致界。因此 Eμ_L∫ℓ⁴≤C Eμ∫X⁴≤C，**Eμ_L M_ℓ≤C**，不增加真实临界 normalized 高矩假设。没有更改原 cutoff，它只用于选数学参考的条件变量。

从 (1) 对任何 bounded label f(q)（可依 R）直接 Cauchy：
  |E f(q)[G(ℓ)−B(ℓ)]|²
       ≤ (C/V) E[f(q)² M_ℓ] E D_ℓ
       ≤ (C'/V)||f||∞² E D_ℓ.                           (2)

### 1C. 实际临界候选的二分：clamped reaction 自身失效，或非clamped隐态熵至少 χ

如已有 regular zero field critical candidate，S=Var q→0，χ=VS→∞。取 bounded Lipschitz normalized label f_R(q)=f((q−m)/sqrt S)（可减均值，f 单调、固定 bounded）。原 q 的实际 stationary zero flux 精确导出
  E f_R(q) G(ℓ)=−(1/V) E f_R'(q)=O(1/(V sqrt S))=o(sqrt S).
因此以下两个分支不可都避开：
- 如果在实际低边际 μ_L 下 clamped mean B(ℓ) 已经出现 critical softening（对应 label force correlation 不再有严格 restoring gap），那么缺口来自**clamped low effective reaction 的真实中间波/低背景条件分布**；不能只说高噪声与小软模相关导致软化。
- 如果实际低边际下 clamped force 仍严格恢复，即某这样固定 label 有 E[f_R(q) B(ℓ)]≤−c sqrt S，则由 (2)
  **Eμ_L D(μ_ℓ||ν_ℓ) ≥ c_1 χ**.
这是原实际全条件高场相对于真高 clamped 参考的 KL；临界候选要有 O(χ) 的非clamped entropy cost，非仅 O(1) 的 finite-box effect。反之若能证明这个实际条件熵为 o(χ)，则严格 clamped restoring 和 genuine regular criticality 不可能同时成立。至今没有证明哪一分支发生；ROUND19 的 deterministic mean Schur 正 margin 不等于这里的 μ_L 条件 clamped restoring。此二分恰可定位实际 extensive background 与历史传递问题，而不偷换原模型是否临界。

## Gate 3：原实际 EPR 的严格非负相对-clamped分量，不需要假设参考可逆

记 s_H=∇_y logρ、s_H^*=∇_y logν_ℓ、r_H=s_H−s_H^*，v_H=b_H−s_H/V, v_H^*=b_H−s_H^*/V。条件归一化低边际不依 y，所以 r_H 正是上节 entropy 的 relative score。每个 ℓ 的 ν_ℓ 真实 active invariant current 满足 div_H(ν_ℓ v_H^*)=0。因此
  Eμ_ℓ <v_H^*,r_H>=∫ν_ℓ <v_H^*,∇(μ_ℓ/ν_ℓ)>=0.
由 v_H=v_H^*−r_H/V 精确得到原全真实稳态 EPR
  Σ = V E||v_L||² + V E||v_H^*||² + (1/V) E||r_H||².
这与参考是否可逆无关；特别原 active clamped EPR 本来就 extensive（ROUND23）。这里第二项在**真实 μ** 下评价，不是把另一个 protocol 的 EPR 数字从原 EPR 中扣掉。第三项是定义明确、非负的 conditional-disequilibrium EPR 分量
  Σ_lag=(1/V)E I_ℓ ≥ (2/C_H) E D_ℓ.                    (3)
并且这是可按任何低标签分组的高条件恒等式。有限 R 严格 IBP：原全 SDE 和冻结高 SDE 的实际 quartic confining radial tail 给各固定阶矩；对高参考有限维椭圆 stationary density 在 y 附近以 r∝(1+V(||y||+||ℓ||)^3)^−1 的球重标度，漂移与其散度系数有界，正解 Harnack + interior gradient 估计给 score 至多多项式增长（常数可依有限 R）；用球截断、加权比分 log cutoffs 后取极限可支付上述 score/current 配对。若用扩展值，可先按条件有限 entropy/Fisher 做局部积分。原全 current 已有有限 EPR 证书。

由 1C 的第二支与 (3)，真正原临界族若 clamped restoring 仍严格而依真实历史反馈补偿，则
  **Σ_lag ≥ c_2 χ**,
在 L∼ξ∼R、χ∼R^(2−η) 的候选标度中，非clamped EPR 每体积 ≥c R^(−1−η)。这是原真实 microscopic current 的一个独立、可区分、正分量，不是把总体 EPR 的 extensive UV 背景误当作 singular critical scaling。第一支（静态 clamped effective reaction 软化）未必产生此分量。此式可导出明确的反证条件：同时证明严格 clamped restoring 与 Σ_lag=o(χ) 将排除该原 regular 临界族。尚无真实 population 证明；也不能从它推出 θ_A≠θ_B，因 camera 可以隐藏此 EPR。

另一个精确 active transfer balance：令 r_L=∇_ℓ logρ−∇_ℓ logμ_L−∇_ℓ logν_ℓ；在相应 finite-R score 配对可积的范围内，stationary full current 对 scalar log(ρ/(μ_Lν_ℓ)) 梯度做功为零，代上面 v_H* orthogonality 得
  E <v_L,r_L> = (1/V)E||r_H||² = Σ_lag .
故此正 entropy 分量可等价写成真实低 current 的 relative-score work。若要用此等式作为上界工具，还需对低参数 score ∇_ℓ logν_ℓ 做统一积分控制；高分解 (3) 不依赖该额外论证。

## Gate 2：原 frozen A/B shared-history 条件 KL 的逐帧差额证书

旧 ROUND14 extra-only heat-flow 精确比较尚欠实际 posterior mismatch；本次换一个精确但互补的因果 conditional 表示。原 shared 两模全五帧 S 完全相同，每台相机 C 只另有独立 Gaussian readout extra 模。P、Q 为该原稳态电影及其帧反转（实际 observation law）。Shared KL I_S 在两相机完全一致。把 extra 记为 Y_0...Y_4；对 P_C 的 history H_j=(S,Y_<j)（**包含整个 shared movie**），conditional latent whitened extra law 为 μ_{C,j}(·|H_j)，在 Q_C 下同一数值 history 的 conditional latent law 为 ν_{C,j}(·|H_j)。Q 下是**逆向真实条件 law**，不是把前向 filter 均值简单倒序。由于原每帧 extra detector Gaussian noise 独立于 shared noise 与所有其它 extra 帧噪声，当前 conditional observation 恰为 μ*N(0,I) 与 ν*N(0,I)。链式 KL 精确：
  I_C−I_S = Σ_{j=0}^4 E_{P_C(H_j)}
                    D(μ_{C,j}*N || ν_{C,j}*N).
故无需两个全电影的大 KL 相减；条件于 shared 全电影时 j=0 也不可擅自删掉。若不用 shared，仅以前帧条件，则 j=0 恰为0。

令 d=m_μ−m_ν，M=Cov_μ+Cov_ν+2I，u=dᵀM^-1 d。对两个平滑观测 law p,q，以 t=M^-1 d，w(y)=t·[y−(m_μ+m_ν)/2]，Cauchy on (sqrt p−sqrt q)(sqrt p+sqrt q):
  (t·d)² ≤ H_unnorm²(p,q) [2 tᵀM t+(t·d)²],
  H_unnorm²=∫(sqrt p−sqrt q)².
所以 H_unnorm²≥u/(2+u)，以及真实 conditional KL≥−2 log(1−u/[2(2+u)])（Rényi order .5 或 Jensen；对 u=0 下界0）。独立 Gaussian smoothing transport 的 conditional 上界 D≤.5 W₂²(μ,ν) 来自任意 latent coupling 的 Gaussian KL 与 joint convexity。因此严格充分排序证书为
  Σ_j E_{P_B(H_j)} [−2log(1−u_B,j/[2(2+u_B,j)])]
      > (1/2) Σ_j E_{P_A(H_j)} W₂²(μ_A,j,ν_A,j),
则原固定五帧 I_A<I_B。每个 term 都在对应该相机原 forward history 下，不能用另一相机 posterior 或将未条件的均值代入。此法减少多时 likelihood 集成维度，定向区分哪一帧/哪一个由共有历史预测的 extra channel 携带时间方向；绝无新物理积分。现有血缘 R3 same-box 的严格条件结果仍有效，但没有从原跨尺度记录完成这些 posterior 项，不能宣称临界族排序。与 ROUND25 的 Hermite+actual mixing 平方上界相互独立。

**结论**：新增真实条件熵/EPR 两分支与 frozen causal ordering 证书。原 fixed-drive actual criticality、clamped low effective restoring vs actual entropy work、跨尺度原相机排序以及独立 z/Jp vs J² 仍 OPEN。