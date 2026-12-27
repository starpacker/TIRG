# 真实条件 Fisher 的切向控制变分上界：左右隐藏预测的方向选择

接续真实 movie 左右 Fisher–Hodge 配对 7c85afe4 与原 12 维真实积分漂移回归 fe18f12a。这里不依靠真实密度 log-concavity，直接把**future/past conditional likelihood 的每一物理 Fisher 方向**变成一个可定价的适应型切向控制问题。该式保留实际非线性 Db、相机的真实低维输出，以及隐藏到可见的耦合。控制只是证明用变量，不是在物理模型或相机上实施新干预。

## 1. 固定初态的实际 direction score 表示

在真实 forward 扩散 dX=b(X)dt+sqrt(2D)dW，初态 x，未来固定 camera times t_j，Y_j=C_wh X_tj+G_j，G_j 标准独立 Gaussian。令 u 为确定性初态方向，J_t 为实际非线性 tangent Jacobian，初态方向导数 J_t u。

任选**适应于隐藏 Brownian 而不依赖 detector G** 的有限能量切向控制 a_t 及其状态 h_t，
  h_0=u,   d h_t = (Db(X_t) h_t + sqrt(2D) a_t)dt.
可取确定性 h(t) 然后反解 a，也可取实际反馈 h。Malliavin Brownian 方向 D_a X_t=h_t−J_t u，故对任意光滑有界 movie test W，
  ∂_u E_x W(Y)
  = E_x[ D_G W[(C_wh h_tj)_j]−D_W W[a] ].
Gaussian 分部时 h 与 detector 噪声独立，Brownian Malliavin divergence 对适应型 a 为 Itô 积分，于是
  ∂_u log q_R(Y|x)
   = E_x[ Σ_j (C_wh h_tj)·G_j−∫ a_t·dW_t |Y].
实际漂移为有限维光滑多项式，可用非爆炸局部化和有限控制矩处理对偶；若反向用 score 漂移，需对真实反向 realization 保留同样的正则性。两个噪声项无条件协方差零（给定隐藏 Brownian，前项噪声均值零）；不假设两个实际 forward/reverse martingale 独立。

因此实际条件 Fisher matrix I_R(x)=E_x[s_R s_R^T] 的确定性方向：
  u^T I_R(x)u
  ≤ inf_{admissible h,a} E_x[ ∫||a_t||²dt+Σ_j ||C_wh h_tj||²].
矩阵形式对 H_tu=h_t, A_tu=a_t，以 E[∫ A_t^T A_t+Σ H_tj^T Cwh^T Cwh H_tj] 为上包。
这是实际 full future movie 的条件 Fisher，不是单帧白化 Fisher 或把隐藏态直接公开。q_L 可用真实逆向扩散 b_− 得到对应的 I_L。no small g/no low SNR。

两个特例明确：
- a=0,h=J_t u，则 Fisher ≤E∑||C J_tu||²，真实高到低 Jacobian 是唯一成本；
- 选择 h_t 始终在不被直接观测的 P_H coordinate subspace，按退耦后的实际线性化反馈推进
  dh=P_H Db P_H h dt,   a=−P_L Db h/sqrt(2D).
  全部 detector cost 精确为零，代价只为 (2D)^−1 E∫||P_L Db h||²。若证明该 high tangent 稳定与真实 cross coupling 有界，即可直接定价隐藏 Fisher，而不用界全部隐藏 current。真实条件 I(x) 还需与 Hodge potential 的随机方向配对，不能以平均 operator 替代逐 x。

## 2. 一个真实 forward 隐藏 Fourier 方向的显式矩界（不依赖实际高带全局收缩）

物理 Fourier e_p，K_p>0，选确定性 h(t)=exp(−K_p t)e_p。实际漂移 b_+=−Kφ−rφ−u Pφ³/6+gP|∇φ|²+H0e0。
  sqrt(2D)a=e^(−K_p t) [ r e_p+(u/2)P(φ² e_p)−2gP(∇φ·∇e_p)].
线性 K 精确消去。||e_p||∞ 和 ||∇e_p||∞ 统一由固定物理 UV 控制，实际 Q 矩已证一致。对真实驻态 x 平均：
  Eρ I_R,pp ≤ C/(D K_p) + ||C_wh e_p||² Σ_j exp(−2K_p t_j).
若该 Fourier 模未被相机直接读出，第二项严格零；第一个成本与记录长短无关。对任意高带 K_p≥κ 适用真实三维实际 u,g,r,H0。不是假设 hidden high dynamics Gaussian，也不把 physical K_p 当 H temporal eigenvalue。

该平均 directional Fisher 矩阵与空间平移交换，按共轭 Fourier block 对角；每个 block 标量。因此 forward 的确定性高模式方向上界不乘模式数。但它不界随机 Ψ(x) 与 I_R(x) 的相关乘积，更未给出实际 conditional high-score suppression 的必要小量（D 变小会增加该上界）。

对真实 reverse b_-=b_+−2v，使用同一 h 会多付
  (C/D)∫exp(−2K_p t) E||Dv e_p||²dt.
利用前次实际 weighted Hodge strain，Σ_p D E||Dv e_p||²=O(g²(1+g² log² b))，故可控制高带**总成本**，但不能从总 strain 猜每个 reverse 方向的统一小量。这正提示需要方向性 strain / conditional transport，而不是迁移被动 Hessian。

## 3. 与真实左右 Fisher 反对称 loop 的下一步

已有 ∂_a E W 的精确 Hodge 配对 |∫ W s_L^T Ψ s_R|≤∫ sqrt(tr(Ψ^T I_L Ψ I_R))。上述是可直接针对真实 hidden-to-camera coupling 做 field-direction 控制的新工具；特别，如果能够在真实左/右 half history 同时构造使高谱方向 score cost 小的控制，并保持 Ψ 的物理方向权重，就能作用于完整零总动量条件 covariance，而非只限条件均值。

本次提供严格 control representation 与具体正向 Fourier 矩估计，未完成高带真实跨耦合的衰减证明，也没有把积分漂移回归 proxy 的对称性当作 KL 消失（前一负对照已说明问题）。实际 critical θ>0、Gate D 仍未通过。未新增物理实验或打开确认集。
