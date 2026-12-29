# 原两线的未中心化预测负部预算

按 [dc057f6 第 5 节](https://github.com/starpacker/TIRG/blob/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0/reports/TIRG_BOUNTY_D-B04_worker/round3/mask/JOINT_ZH.md) 的预测误差思路，以下给出由**每个样本的实际幅度比和相位**计算的充分条件。只需求一次由补壳路径驱动的无噪预测。这里的预算用样本内的幅度比插值，协作原文用全局低功率比，两种预算的数值不能直接互换。

## 1　可在补壳路径上计算的量

沿用 [两线表](README.md) 的 $\tau_0=-1$、四个荷、$\mathcal A$ 和 $P_W$。用该表的行权 $d_+$ 乘 $r=\pm q_+$ 的两行，另一线不变。取工程预测
$$
 \widehat H=\sqrt R\,u(0),\qquad
 \dot u=P b((I-P)\psi+u),\qquad
 u(-K\log R)=0,
$$
其中 $P$ 为原宽 12 壳，$K$ 是充分大的固定常数。令 $e=m-\widehat H$。

依两线文第 4 节，把每个样本的 $w=W\max(|X_{q_+}|^2,|X_{q_-}|^2)$ 提到矩阵外，归一幅度为 $(1,t)$ 或 $(t,1)$。原非恒定矩阵 $M_z^f(t)$ 取两线文的 $M_z(t)$ 将 $D$ 换成 $D^f/m_{\rm abs}$，两者均已计 $d_+$。令 $t=(1-\lambda)t_0+\lambda t_1$ 为所属区间的线性插值。将下列四个 Hermitian 矩阵**分别**取正负部，在块内把正部相加为 $N_z^+$，负部绝对值相加为 $N_z^-$，
$$
 (1-\lambda)M_z(t_0),\quad \lambda M_z(t_1),\quad
 -\lambda(1-\lambda)N^{-2}M_z^{\rm var},\quad
 M_z^f(t)-M_z(t),\qquad N=32 .
$$
这里必须保留第四项，即使前三项全为零。和满足 $N_z^+-N_z^-=M_z^f(t)$。由于取正负部与插值不交换，不能把 $N_z^\pm$ 直接换成 [均值文](mean.md) 第 2 节的单个正负特征投影。

对任意工程壳向量 $Y$，令 $Y_z=(Y_{z+r})_{r\in\mathcal Q_z}$ 为此块的列。定义
$$
 \mathfrak N_\pm(Y)=\frac{\alpha}{2\pi_{\rm circ}P_W}
 E\!\left[w\sum_z Y_z^*N_z^\pm Y_z\right],
 \qquad B_-=\mathfrak N_-(\widehat H).
$$
对矩阵 $C$ 按 $YY^*\mapsto C$ 作迹延拓，$\mathfrak N_+(C)-\mathfrak N_-(C)=\alpha T_W^f(C)/(\pi_{\rm circ}m_{\rm abs}P_W)$。$B_-$ 的计算不需要条件高场分布、后验均值或协方差。

## 2　下界与预算

下表各行有
$$
 \mathfrak N_-(e)\le\beta+o(1),\qquad
 \frac{\alpha T_W^f(C^\pi+mm^*)}{\pi_{\rm circ}m_{\rm abs}P_W}
 \ge \gamma+\mathfrak N_+(m)-B_--2\sqrt{\beta B_-}-o(1).
 \tag{5}
$$
第二式沿 $B_-$ 有界的序列理解。特别地，$\limsup B_-\le b$ 即可转移严格正号。

| 原列 | $d_+$ | $\gamma$ | $\beta$ | 可用 $b$ |
|---|---:|---:|---:|---:|
| A 的 $c_A,a$ | 1 | .263908 | .468758 | .0293 |
| B 的 $c_B,a$ | 1 | .243646 | .579047 | .0213 |
| A 的 $c_A,a$ | $31/43$ | .211459 | .459763 | .0199 |
| B 的 $c_B,a$ | $25/49$ | .126168 | .578698 | .0062 |

**证明。** 记 $C_e=C^\pi+ee^*$。两线文第 3 节矩阵上界可直接用于 $C_e$。这正是协作 JOINT 第 3 节中在取条件均值最小性前的预测误差界，原证明对有限个确定性算子范一致有界的模板成立。具体地，真实 $PX-\widehat H$ 的条件二矩为 $C_e$，$u$ 的启动足够早，最后删噪窗开始时的物理误差在每个固定阶概率范下为 $O(R^{-1/2})$，由壳收缩和噪声迹 $O(R^{-1})$ 得出。其余删噪和高斯迹误差按该节使用。此处没有要求 $e$ 对真实高噪声独立。

第四个矩阵的算子范为 $O(R^{-1})$，其正负部费用对 $C_e,C^\pi$ 均为 $O(R^{-1})$ 的归一量，由有限重叠和全壳迹上界得到。对 $m,\widehat H$ 不作此代换。前三个矩阵中各端点正投影用 $C^\pi$ 下界，负投影用 $C_e$ 上界，第三项只计其负部上界。两线文式 (2) 的同一核算因此给出
$$
 \mathfrak N_+(C^\pi)-\mathfrak N_-(C_e)\ge\gamma-o(1).
$$

还需估计 $\mathfrak N_-(C_e)-\mathfrak N_-(C^\pi)=\mathfrak N_-(e)$。对每个端点的负迹 $\ell_-$，在有效指标数为 $n$ 的块内，负特征向量满足 $\rho\le n,\ b_v\le1-1/n$。所以上界用两线文的
$$
 \ell_-\left[1-G(n,1-1/n)\right].
$$
把各块按相同角积分相加并除以 $2(1+t_i^2)$（角量已经除过 $\pi_{\rm circ}$），再取所有端点、两种顺序的最大值 $A$。第三项只以两线文的单线正迹上界 $B$ 计费。因分母的线性插值至多多出 $h=1/(4N^2)$，全费用不超过 $(1+h)A+hB+o(1)$。[脚本](check.py) 验证各行 $(1+h)A+hB<\beta$ 和 $(\gamma-b)^2>4\beta b,\ \gamma>b$。在负部把 $m=e+\widehat H$ 展开，用半正定 Cauchy 控制交叉项即得 (5)。

这里控制了预测误差对方向预算的占用，尚未证明给定驱动和质量轨道下实际预测满足 $B_-$ 阈值。另一种选项见 [跨历史转移](../feedback/route.md)，它直接控制真实后验差，留下较早低历史本身的均值平方。这两套充分条件没有相加。
