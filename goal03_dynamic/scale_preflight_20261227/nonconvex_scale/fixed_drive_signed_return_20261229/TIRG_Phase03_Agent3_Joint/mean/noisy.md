# D-B02 → D-B03 · 对原带噪观测的薄壳项作替换

本节把 [真实低历史比较](README.md) 中**允许任意路径倾斜**这一点用于原电影。对应上游 [条件副本式 (4)](../../tirg_actual_low_path_KL_tail_unwhitened/WEIGHTED_CONDITIONAL_REPLICA.md) 和 [联合符号增量式 (3)](../../tirg_actual_low_path_KL_tail_unwhitened/JOINT_SIGN_SYNERGY_TRANSFER.md)。保持相同真实收缩窗。结论可用于每个确定性曝光时刻，亦可作确定性单位质量时间平均。没有把低历史包含关系当作输入。

## 1. 从投影方差到可带任意标记的实际偏差

在各真实前向臂上，取工程壳场 $H$、连续正交余部历史 $\mathcal L_t$。播放反向时，先换算到原物理前向曝光时刻。令 $\mathcal E$ 包含该臂标签与该时刻的 $\mathcal L_t$。在臂内写 $m=E[H\mid\mathcal E]$。取 $\mathcal E$ 可测实对称压缩 $M$，及 $\mathcal E$ 可测向量 $a$，其范数不超过 $C(|L|+|m|+\sqrt R)$。定义
$$
 Q=\frac{H^\top MH+a^\top H}{R},\qquad
 Q_0=E[Q\mid\mathcal E],\qquad D=Q-Q_0.
$$
可乘以已知的符号或播放标签。对每个预设 $A>0$ 有常数 $C_A$ 使
$$
 \mathbb P\{|D|>C_A\ell^{C_A}/R\}\le e^{-A\ell^2},\qquad
 \ell=\log(eR).                                                   \tag{27}
$$
确实，令 $\xi=H-m$。中心二次部分由 $|\xi|^2+\pi|\xi|^2$ 上包，原高阶中心矩在常数高度以上有 $e^{-cR^2}$ 尾。余下线性部分的方向为 $v=(2Mm+a)/|2Mm+a|$，零时任定。幅度以指数小例外不超过 $C\sqrt R$。由 (14)，令倾斜权为 $|v^\top(H-M_{\rm pred})|^2$ 超过两倍所证上界的事件指标，$M_{\rm pred}$ 是仅用低历史的公共预测过程。只要该事件质量至少 $e^{-2A\ell^2}$ 就会矛盾。同理取低历史事件并用 Jensen，可将 $H$ 换为 $m$。故 $|v^\top\xi|\le C_A\ell^{C_A}/\sqrt R$，得 (27)。这里需要 (14) 的任意倾斜，不可仅从平均协方差推出。各臂固定有限混合不会改变该结论。

特别地，对任意预设 $A$ 可分为 $D=D_b+D_r$，其中 $D_b$ 为截断到 $[-b,b]$ 的变量，$b=C_A\ell^{C_A}/R$，$\|D_r\|_2\le e^{-A\ell^2}$。只需在 (27) 中增大常数并用 $D$ 的固定四矩至多多项式。下文 $\lesssim_*$ 隐去固定对数幂，余项可在推导前按任意所需精度选择。

## 2. 不要求观测与低历史嵌套

令 $\mathcal C$ 为原观测的任意 cut，包括原 A、B、共同或联合电影及其前缀，标记可以含未来帧。对真实联合律的任意标记 $|U|,|W|\le1$，$\|U\|_2\le p_B,\|W\|_2\le J_B$，有
$$
 \left|E\left[U\{\operatorname{Cov}(Q,W\mid\mathcal C)
                 -\operatorname{Cov}(Q_0,W\mid\mathcal C)\}\right]\right|
 \lesssim_* p_B J_B/R+O(R^{-\infty}).                            \tag{28}
$$
对 $D_b$ 直接用条件 Cauchy 和两标记的二范；对 $D_r$ 用其二范即可。对任意两个 cut $\mathcal C_1,\mathcal C_2$，即使不嵌套，另有
$$
 E[|W|^2\,|E[D\mid\mathcal C_2]-E[D\mid\mathcal C_1]|^2]
 \lesssim_* J_B^2/R^2+O(R^{-\infty}) .                           \tag{29}
$$
因为截断部分之差至多 $2b$，余项由条件收缩。这在上游副本问题中可直接取 $\mathcal C_1=S$（原共用读数），$\mathcal C_2=Y_A$，$W=W_B$。若源为 $Q$，左侧控制的是把该源换为 $Q_0$ 时**增量的误差**。不要求 $E[W_B^2\mid Y_A]=E[W_B^2\mid S]$。

## 3. 联合相机的连续读数增益

用上游已核的噪声匹配，给定原 $Y_B$，记 $X$ 为原 A 独有第三腿的白化潜在读数向量。仅作分析分解，$V_\lambda=\lambda X+B_\lambda$，$0\le\lambda\le1$，终端就是原独有高斯读数，Brownian 与臂及路径和共用读数独立。记 $\mathcal F_\lambda=\sigma(Y_B,V_s:s\le\lambda)$。对不含这份新探测噪声的源 $Z$，
$$
 dE[Z\mid\mathcal F_\lambda]
  =\operatorname{Cov}(Z,X\mid\mathcal F_\lambda)\cdot dI_\lambda
  =g_Z\cdot dI_\lambda
$$
由条件高斯似然直接微分。若 $Z$ 含该噪声，则下文用实际条件鞅增益 $g_Z$，不可直接当作协方差。对 $u_\lambda=E[U\mid\mathcal F_\lambda]$，
$$
 E\int_0^1 |u_\lambda|\,|g_Q-g_{Q_0}|\,|g_W|d\lambda
 \lesssim_* p_B J_B/R+O(R^{-\infty}).                            \tag{30}
$$
证明只需过滤鞅。在有界部分，任意停时后的 $|g_{D_b}|^2$ 条件积分至多 $b^2$，由剩余条件方差给出。对 $|u_\lambda|^2$ 作层积分，以 $|u|$ 首次越过该层为停时，得
$$
 E\int |u|^2 |g_{D_b}|^2
 \le b^2 E\sup |u|^2\le4b^2 p_B^2 .
$$
再用 $E\int |g_W|^2\le J_B^2$ 和 Cauchy。余项用 $|u|\le1$ 及 $E\int |g_{D_r}|^2\le\|D_r\|_2^2$ 即可。相同证明适用于任一原前缀到下一曝光的高斯分解。取独有第三腿的单次曝光也无需整个联合向量的最小密度。

式 (28)–(30) 仅价格化真实薄壳二次源中的 $D$。$Q_0$ 含 $m^\top M m,\operatorname{tr}M\Sigma,a^\top m$，以及臂间和历史间变化，仍保留在**原观测**中。上游指定的 $\sigma X_{c_B}^{\rm phys}$ 本身是低模，不能直接当作 $D$。也不能将无标记的偶项乘上 $p_B$，或据此断言 $p_{AB}^2-p_B^2$ 已满足目标。对任何含额外工程系数的源，应先将系数乘回上述价格。
