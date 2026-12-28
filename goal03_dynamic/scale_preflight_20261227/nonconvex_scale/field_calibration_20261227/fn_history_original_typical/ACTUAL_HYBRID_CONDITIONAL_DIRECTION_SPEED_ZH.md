# 真正有向条件概率的切口速度：共享漂移变成条件协方差，增量全谱 Fisher 上界
2026-12-28。原固定物理驱动稳态五帧，实际正向 L=Δ+b∇、实际倒向 L†=Δ+b†∇，共同 invariant ρ。v=(b−b†)/2 为实际 stationary current，div(ρv)=0。此处仅数学切口插值，不更换物理实验或增加样本，适用于原 A 及 B。与 raw ±drive d×B telescope 互补，而非将混合路径当作真正正放实验。

## 1. 真条件切口分母精确消项
时间 T=4h，τ∈[0,T]。构造真实合法的**数学** hybrid Markov path：在0到τ用实际 P，在τ到T用实际 P†（初态ρ，两个 generator 均守恒同ρ）。τ=0整条真实倒放；τ=T整条真实正放。用原 shared noisy history B=(a,b)=s 的 Gaussian likelihood product K_S，third c 的固定 cell j 的 detector likelihood product K_j (0≤K_j≤1)。定义
 Z_S(τ)=E_hybrid K_S, Z_j(τ)=E_hybrid K_S K_j, c_τ(s,j)=Z_j/Z_S.
这就是 hybrid conditional third probability。Z_S>0。任意切口所在 gap，由实际前后传播链分解（past chain f_L^S uses adjoints of earlier forward transitions, future f_R^S uses actual reverse transitions），
 Z_S=∫ρ f_L^S f_R^S;
 f_{L,j}=f_L^S r_L, f_{R,j}=f_R^S r_R,
 r_L,r_R∈[0,1] 是给定切口状态、shared 对应半段的真实 third propensity，包含该侧全部 third frames。切口条件状态 law μ_τ^S(dx)=ρ f_L^S f_R^S dx/Z_S；因 past/future given cut state independent, E_{μ_τ}r_L r_R=c_τ，**严格真均值**，不是 raw cross-drive 左右乘积默认等于同物理条件 law。

切口向右, forward gap 增而 reverse gap 缩，使
 Z'_S = 〈f_L^S,(L−L†)f_R^S〉ρ =2〈f_L^S,v·∇f_R^S〉ρ.
同样 Z'_j with full likelihoods。商法则给
 c'_τ=2 E_{μ_τ}[v·{(r_Lr_R−c_τ)∇log f_R^S+r_L∇r_R}].
用真实 divρv=0 对左、右项反对称化：
 **c'_τ=E_{μ_τ}[(r_Lr_R−c_τ) v·(∇log f_R^S−∇log f_L^S)
                       +v·(r_L∇r_R−r_R∇r_L)].**
对每个 gap 成立，切口通过 measurement frame 时 c_τ 连续。shared current 的纯 a,b 部分已经完整消去；剩下第一项是**真实条件协方差**，因为 Eμ(r_Lr_R−cτ)=0。故任何仅造成共同 shared likelihood 乘法的方向响应对 c′ 完全无贡献。second term 是第三模条件 propensity gradient。若 r_L,r_R 在切口状态上均常数，则条件 c'=0，即使 shared arrow 不为零。

例如第一项严格可由 √(cτ(1−cτ)) sqrt Var_μ[v·(∇log f_R−∇log f_L)] 外包（0≤r_Lr_R≤1），仍可能相当粗；真正相对 fee 必须利用它们的有号重叠。ratio r 在每一侧服从 true conditioned Doob PDE，shared detector multiplier cancels, third detector 固定概率乘子更新，非 uniform domain 下的空想 Gaussian。

## 2. 整个 conditional increment 的相对 Fisher 上界，不需逐一选择方向
对 third 的任意固定 finite/countable measurable cell partition j，c_τ(s,j) 为概率向量（零 Lebesgue cells 去掉）。定义真实条件切口 Fisher speed
  F_τ(s)=Σ_j |c'_τ(s,j)|² / c_τ(s,j).
这已减去 shared likelihood score。实际上若 Z_{S,j} 是 hybrid full joint density/probability 对 s 的密度，则
  ∂τ log c_τ = ∂τ log Z_{S,j}−∂τ log Z_S,
  E_{j|s} ∂τlog c_τ=0,
联合 score 的平方期望减 shared score 平方期望，正好等于 E_{s~Z_S(τ)} F_τ(s)。无需假设全场 Fisher 小。

设 r(s)=P(λ=+|B=s) 是两真实 endpoint 的 equally likely direction posterior prior（λ=+ forward），M_B=(P_B+Q_B)/2。对 third 这些 cells，
 H_inc,cell =4 E_{M_B} r²(1−r)² Σ_j [(c_T−c_0)^2/(r c_T+(1−r)c_0)].
因 (√c_T+√c_0)^2 ≤ (r c_T+(1−r)c_0)/(r(1−r))，严格
 H_inc,cell ≤4 E_{M_B} r(1−r) Σ_j (√c_T−√c_0)^2.
由路径 length 与 Cauchy on each gap（总区间 T）
 Σ_j (√c_T−√c_0)^2 ≤ (T/4)∫_0^T F_τ(s)dτ.
故**全方向 posterior increment**的充分费用：
 H_inc,cell ≤ T E_{M_B} [r(1−r)∫_0^T F_τ(s)dτ].
若统一控制任意 refined third cell partition，单调信息收敛给 H_inc（全 third C），也可直接用 conditional continuous densities 与对应 Fisher积分（需合法 differentiation）。该 bound 使用 endpoint weights r(1−r)（共享方向已确定时不花 incremental cost），并且每个切口的 true conditional centered current。若把 F_τ 的 s 积分换成 hybrid 自己的 shared law，则必须另付 endpoint/hybrid 比较；这里不作该偷换。无 shared density lower 的 uniform assumption。

## 3. 固定 hybrid path martingale 能量可付一个梯度价格，但不能跨 moving cut 直接积分
对某固定 τ 的 hybrid path 及给定 shared s，future third likelihood ratio r_R(t,X_t) 为真 Doob propensity。M_t=(已见 third likelihood factors) r_R(t,X_t) 是 bounded martingale，观测帧两侧 propensity 与累积第三 likelihood 相乘保持连续。因此
 2 E_{conditioned hybrid}[∫ (past K_j)^2 ||∇r_R||² dt] ≤ c_τ(1−c_τ).
相应 past reverse martingale 类似（用真实对过去的条件 law）。然而这个是**固定 τ hybrid law 沿其时间 t** 的能量，不是 moving-cut family τ↦μ_τ，在每个 τ 仅取 cut-time gradient 的积分。不能直接将上述不等式替换为 ∫_τ E_{μτ}|∇r|²。真正能控制 moving cut 的 local gradient/smoothing 仍需物理费。root raw ±drive 公式还使用 cross-sign 左右链，那里 μτ 同样不能默认是真 same-sign path；这是不同接口。

## 4. 固定非零驱动及 Jp 目标剩余
对于原 H=0、A 的可见读头在实际 spin×π translation parity 下固定，实际 +g 和 −g hybrid movie law 经同一 state transform 相等。因此 c_τ(+g)=c_τ(−g)，每个切口 derivative 也是 drive-even。可将两个实际 currents 配对为真实 V_s,V_a 的 even/odd 路径项，其中 V_s 可用已证 d×Va 的无奇异解、奇 propensity 需实际 signed history bound；同符号 hybrid conditional score 公式本身不自动支付 d×J 的相对因子。真 reverse generator sign-difference 涉及真实 stationary score，不能只替换为 −b1。此处已经严格消除了任何与第三模无关的纯共享漂移响应；剩下 covariance, propensity gradient 及真实 forcing parity matching。

若能证 shared H_ab≤p²J²ξ^{o(1)}，且上述 endpoint-weighted true third conditional Fisher speed 的积分乘 T≤p²J²ξ^{o(1)}，则 A 完整 posterior H_A≤p²J²ξ^{o(1)}，再独立付款 KL/H 尾或采用真实 signed copula log 的 KL 上包。尚无实际临界 uniform cost，未声称 Gate D pass。无新物理积分和确认集。

### 同一条 homotopy 的可积 Dirichlet 改善
上面 moving cut 是逐点 cancellation。独立推导的整条数学 interpolation L_θ=Δ+∇logρ·∇+θ v·∇（θ∈[-1,1]，同一真实ρ）在固定 θ 对整条路径作 Duhamel 微分；同样的 centered propensity 公式在 θ derivative 中变为固定-θ 的各 cut 积分并乘1/2。这样上述 martingale 的能量可在同一条 θ 条件路径上真正积分（past propensity Jensen：r_L² ≤ E[(past K_j)²|X_t,shared]），不犯 moving-cut 误用。详见协作者独立报告；该数学 interpolation 不声称是另一个物理驱动。梯度和 shared-likelihood score 的条件费用可以分别用 conditional variance / relative entropy 给绝对积分界，但实际 directional overlap 中的 p_R J_R 仍无 scale-uniform 价格。无新实验。
