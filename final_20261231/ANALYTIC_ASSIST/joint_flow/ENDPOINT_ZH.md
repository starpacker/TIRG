# 分层检验的端点与无预测矩版本

沿用[分层证明](../joint/LEVELS_ZH.md)，$\chi\to\infty$，$Y=(q-Eq)/s,\ \phi=(-L)^{-1}Y/\chi-b_R,\ v=s\partial\phi$，$s^2={\rm Var}(q)$。取任意平移 $b_R$。在每个固定盒置 $\pi_R=\operatorname{Law}(\phi)$，
$$
 h_R(t)=E[Y{\bf1}_{\phi>t}],\qquad \lambda_R(dt)=h_R(t)\,dt
     =E[\|v\|^2{\bf1}_{\phi\in dt}].
$$
下文只计算原稳态和解析不等式，没有新动力学积分。

**结果。** 原分层结论中 $\sup E|\phi|^\alpha<\infty,\ \alpha>2/3$ 可以替换为
$$
 \lim_{K\to\infty}\limsup_R
    \int_{|t|>K}\sqrt{d\pi_R\,d\lambda_R}=0 .                  \tag{1}
$$
在此假设下甚至允许 $\phi$ 的分布不紧。沿子列把 $(Y,\phi)$ 放在 $\mathbb R\times[-\infty,+\infty]$ 上取弱极限 $(Y_*,\phi_*)$，响应归一化后可同时取收敛子列。取 $\pi=\operatorname{Law}(\phi_*)|_{\mathbb R}$，$h(t)=E[Y_*{\bf1}_{\phi_*>t}]$，$\lambda(dt)=h(t)dt$。注意 $h$ 包括 $\phi_*=+\infty$ 的贡献。则
$$
 \begin{aligned}
 r&=\lim R_F/\chi,\quad a_0=\lim R_a/\chi,\quad
 \mathcal H=\bigg(\int_{\mathbb R}\sqrt{d\pi\,d\lambda}\bigg)^2\in[0,\infty],\\
 r^2&\le\mathcal H,\qquad a_0 r\ge c r^2-\omega\mathcal H ,
 \end{aligned}                                                 \tag{2}
$$
系数与[全窗结论](CENTERED_ZH.md)完全相同。若 $\pi$ 在有限实数上只有原子或奇异支撑，则在 (1) 下两个归一化响应都消失。

## 1. 只需一阶一致可积

由条件 Cauchy，对任何 Borel 集 B，
$$
 E[{\bf1}_{\phi\in B}\|v\|]\le\int_B\sqrt{d\pi_R\,d\lambda_R}.
$$
在 $[-K,K]$ 上有 $E[{\bf1}_{|\phi|\le K}\|v\|^2]\le K$，由 $h_R\le1/2$ 得到。因此 (1) 给出 $\|v\|$ 一阶一致可积。

[一阶角度证明](FIRST_ANGLE_ZH.md)的熵费用也适用于这里的 $v$。具体地，用 $\rho=(1+\|v\|)/(1+E\|v\|)$，因 $\chi\to\infty$，有 $\log E\rho^2<.26 V$。所以
$$
 \sup_R E[\|v\|\cdot Q]<\infty,\qquad Q=\int X^4.
$$
对任何事件 B，由 $\|A\|^2\le5Q,\ \|PX^2\|^2\le Q$ 得
$$
 E[{\bf1}_B (\|A\|+\|PX^2\|)\|v\|]
 \le C\big(E[{\bf1}_B\|v\|]\big)^{1/2}.                        \tag{3}
$$
故主动和常平移两条线性配对也一致可积。这正是把[截断证明](../joint/TRUNCATED_ZH.md)中的高于一阶矩替换掉所需的条件。具体而言，该文的端点函数 $\Phi$ 与 $g S$ 在固定截断半径下至多为常数乘 $\|v\|$。小概率跨格的误差由以上一致可积性消失，$v$ 被截断成 $g^{3/2}v$ 后的线性误差由 (3) 和一阶一致可积消失。有限个标签下按有正概率的慢格选取初态时，任一时刻相对于稳态的密度均有统一上界，故这些论证在每个标签仍成立。全部平方代价仍先在固定截断上取极限。

对有限端点处的连续区间，$h_R\to h$ 由 $Y$ 的二阶矩有界给出，$h$ 仍局部可积。光滑紧支撑函数测试和有界区间的慢变化证明不变。由[分层证明](../joint/LEVELS_ZH.md)第 2 节，任意有限区间内取细分，得到 (2) 的局部版本。对局部的主动响应也有
$$
 |a_I|\le C\bigg(\int_I\sqrt{d\pi\,d\lambda}\bigg)^{1/2}
$$
在端点连续的 I 上成立。确实，对每个细分先用上面的条件 Cauchy 和 (3)，再取极限，最后细分到根号积分。因 (1) 控制两个线性响应在实轴尾部的贡献，放大有界区间可恢复它们的总值。弱收敛下根号积分只有上半连续性，不能把有限盒的上界作为极限律的上界。(1) 本身只用于尾部的一阶响应，(2) 允许右侧的代价为无穷。下节的预测矩条件则总给出有限代价。

## 2. 显式的矩条件与尖锐端点

对任意 $p\ge2$，设
$$
 \alpha=\frac{p}{2p-1},\quad \sup_R E|Y|^p<\infty,\quad
 \sup_R E|\phi|^\alpha<\infty .
$$
只需 $|Y|^p$ 和 $|\phi|^\alpha$ 二者中至少一者一致可积，就有 (1)。所以例如只需 $|\phi|^{2/3}$ 一致可积。若标准化零模有一致有界四阶矩，只需 $|\phi|^{4/7}$ 一致可积。任一幂次再提高一个任意小正数即给出所需的一致可积性。证明是
$$
\begin{split}
 \int_{|t|>K}\sqrt{d\pi_R\,d\lambda_R}
 &\le m_K^{1/2}
       \bigg(\int_{|t|>K}|t|^{-\alpha}h_R(t)\,dt\bigg)^{1/2}\\
 &\le (1-\alpha)^{-1/2}
   m_K^{\,1-1/(2p)}\,
   \big(E[|Y|^p{\bf1}_{|\phi|>K}]\big)^{1/(2p)},\\
 m_K&=E[|\phi|^\alpha{\bf1}_{|\phi|>K}].
\end{split}
$$
第二步将正负半轴分别积分，出现 $E[|Y|(|\phi|^{1-\alpha}-K^{1-\alpha})_+]$，再用 Hölder 及 $(1-\alpha)p/(p-1)=\alpha$。同法对极限律取 $K=0$，得 $\mathcal H\le (1-\alpha)^{-1}(E|\phi_*|^\alpha)^{2-1/p}(E|Y_*|^p)^{1/p}$。

两个端点矩都只有有界性时，抽象标量通量式不足以推出 (1)。取 $M\to\infty,\ \epsilon=M^{-\alpha}$，$\phi$ 以概率 $1-\epsilon$ 为零，另以概率 $\epsilon$ 在 $[-M,M]$ 上均匀。非零部分取 $Y=\operatorname{sgn}(\phi)\epsilon^{-1/p}/2$，零处取对称的两个有界值使 $E Y^2=1$。则 $h_R(t)=\epsilon^{1-1/p}(1-|t|/M)/4$ 在 $|t|<M$ 成立，区间外为零。给非零部分赋予 $\|v\|^2=(M-|t|)\epsilon^{-1/p}/2$，零处赋值零，便恰好满足标量通量式。两个端点矩都一致有界，但根号积分的尾部不消失，因其量级为 $\sqrt M\,\epsilon^{1-1/(2p)}=1$。这只是说明标量论证的边界，不是原 M1 的反例。
