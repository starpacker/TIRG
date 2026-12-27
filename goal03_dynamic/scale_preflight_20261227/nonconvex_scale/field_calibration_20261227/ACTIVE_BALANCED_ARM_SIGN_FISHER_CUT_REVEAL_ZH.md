# 真实 balanced-arm 的 sign-score Fisher 与无噪 cutpoint 揭示代价

对接真实 collaborator Eq(13)/(14)，继续约束本分支 5d1df37 中的 r_f, S_o。以下是对实际 arm 概率及其 low-coordinate Gaussian smoothing 的精确 Fisher 关系。它分别指出要控制的 sign gradient、真实 cutpoint 看见 x 所带来的额外辨向信息；不将原 Π 偷换成 noisy projection，也没有新增中间相机实验。

## 1. Odd score 的严格分解与可定价矩

固定 x 的真实 ± arm density bar f±，balanced m=(f++f-)/2，r=(f+−f-)/(f++f-)，s=d_x log m。原 s±=d_x log f±，则
  s±=s±d_x r/(1±r),
  S_o=( (1+r)s+ − (1−r)s− )/2 = r s+d_x r.
精确 Fisher chain identity at fixed x：
  .5 Σ_ε E_{fε}||sε||²−E_m||s||²
    = E_m ||d_x r||²/(1−r²)
    =: I_sign|x,arm.
对矩阵版本同样成立。这是真正 conditional sign-gradient Fisher，而非总 likelihood Fisher；保守上界不应把两边的可逆普通 score 当作 odd source。
用 p>2, s_p=1−2/p, M_f(x)=E_m r²，
  E_m||S_o||²
  ≤2 I_sign|x,arm+2 ||s||_{L^p(m)}² M_f(x)^{s_p}.
跨 π 平均保留相应 Hölder (不能把 conditional moment 与 x 的相关性丢掉)。因此对方 Eq13/14 的目标可具体分成 sign-gradient Fisher、arm sign contrast 及普通 even score 的固定高阶矩。

对于 full-state likelihood f_ε(y|x,z)，在固定完整状态也定义 m_z,r_z,ℓ_z=d_x log m_z。前文 gauge 中 actual balanced full state odd score
  L_o=E[S d_x log f_S |x,y]=E[r_z ℓ_z+d_x r_z |x,y]
真实后验条件积分。Jensen使其 L² 费用不超过 actual full-state arm 低坐标 odd score 的 L² 费用；再套同一分解。不过该 full-state sign r_z 可能很大，不能由已观测 m_f 的小 r 自动控制。在实际 tangent control 表示中应针对低坐标的 odd score 差，而非 full-dimensional hidden path KL。

## 2. 无噪 low cutpoint reveal 的 exact heat dissipation

实际 collaborator auxiliary arms 给定真实无噪 x，故 J_arm^cut=E_{π m}r² 是 sign label 能由 (x,Y_arm) 辨出的二矩。它可能大于仅由真实 camera Y_arm 辨出的量。若 cutpoint 位于实际拍摄时刻，加入该时刻原独立 Gaussian detector 读出 Y0=x+G（或白化线性等价），从数学上是对 (x,Y_arm) 的 x 部分做 Gaussian convolution，不需生成新数据。整个现有 camera movie 的该边际与此 smoothing 一致（对始于下个拍摄点的 arm）。

记 p,q 为真实 (x,Y_arm) 正反联合密度，同一 x marginal π；m_t,r_t 为只在 x 以 Cov= t Σ_noise 的 heat smoothing 后的 mixture 与 contrast。对任意 t>0，heat PDE 给
  ∂_t m_t=.5 div(Σ_noise∇m_t),
  ∂_t r_t=.5 Σ_noise:∇²r_t+∇log m_t·Σ_noise ∇r_t.
精确
  d J_t/dt=−∫ m_t ||Σ_noise^1/2 ∇_x r_t||², J_t=∫ m_t r_t²,
  J_cut−J_camera =∫_0^1 E_{m_t}||Σ_noise^1/2∇r_t||² dt ≥0.
无须 stationary Gaussian field；热平滑仅为原真实 detector 的数学等价。可逆点 r=0 时 cost 精确0。此式在 x physically whitened 变换后相同（单位噪声时 Σ=I，需与原 d_x 变换匹配）。它是**无噪切口揭示**相对于真实 camera 的额外 direction information 精确量，不可只因为 SNR 大就说趋零。

这给下一步一个自洽可能性：在真实拍摄时刻，J_cut=J_existing_movie+heat loss，可以用较短实际 movie 的方向辨识度约束 arm J，而非让所有隐藏历史得分独立最坏定价；只有能够证明 heat loss 小才能完成归纳。对于帧间内部 cutpoint，额外 Gaussian readout 只是数学 smoothing，不是已有实际帧；若替换原 Π，必须严格补回与 camera emission multiplication 不交换的误差，当前未采用该替换。

## 3. smoothed score 的一条逆问题友好 bound

对任意已知真实 combined (x,Y_arm) contrast r_0，添加独立 N(0,Σ_noise) 以后，r_t=E[r_0|Y_arm,x_t]。在 whitened Gaussian noise notation G， 
  (t Σ_noise)^1/2 ∇_x r_t = Cov(r_0,G |Y_arm,x_t)
（符号按 G=x_t−x 正负，不影响 norm）。
故任何 q>1，
  E_{m_t}|| (t Σ_noise)^1/2 ∇r_t ||²
    ≤ E[E(r_0²|obs) E(||G||²|obs)]
    ≤ (E r_0²)^(1−1/q) (E||G||^(2q))^(1/q)
（用 r_0²≤1、条件 Jensen 和 Hölder）。
因此真正 Gaussian smoothing 后的 odd score 在原 contrast 已小的情况下有实际幂传递，不需满支撑 overlap floor。注意 t→0 的奇异代价 1/t，不能据此单独界整段 heat loss。原 auxiliary Eq13 的无噪 t=0 艰难项仍须实际方向控制。

本报告将 arm sign 贡献拆成真实 Fisher difference 与 cutpoint 独立可审计的 detector reveal cost；尚没有证明 fixed-drive 的 actual arm r 或 full-state odd gradient 的一致负幂。Gate D 未通过，无新增物理轨迹。
