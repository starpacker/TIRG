# 任意时间网格下的零模后验协方差和熵

沿用[双边谱界](TRANSFER_ZH.md)的原模型与记号。任取 $t_1<\cdots<t_n$，令 $Z=(q_{t_i})_{i=1}^n$，$\mathcal P=\sigma(\psi_t:t\in\mathbb R)$ 为非零模全部历史。设
$$
 G_{ij}=e^{-|t_i-t_j|},\qquad
 \det G=\prod_{i=2}^n (1-e^{-2(t_i-t_{i-1})}).
$$
行列式公式从末行起依次减去上一行乘 $e^{-(t_i-t_{i-1})}$ 即得。原热尺度为 $D=1/V$。所有下述常数与盒长、质量、网格间距和 $n$ 无关。

**结论。** 对充分大盒有
$$
 \begin{aligned}
 cD G &\preceq E\operatorname{Cov}(Z\mid\mathcal P)\preceq CD G ,\\
 E\,\mathcal I(Z\mid\mathcal P)&\preceq C D^{-1} G^{-1},\\
 h(Z\mid\mathcal P)
 &=\frac n2\log D+
    \frac12\sum_{i=2}^n\log(1-e^{-2(t_i-t_{i-1})})+O(n) .
 \end{aligned}                                                        \tag{1}
$$
$\mathcal I$ 表示条件密度对 $Z$ 自身平移的 Fisher 信息矩阵，$h$ 为自然对数微分熵。第一行是半正定序，不能读作每个元素分别有指数上下界。逐项非负见[条件关联](ASSOCIATION_ZH.md)。最后一行将单点时刻的热宽度结论扩展到任意密集或不规则网格。

## 1. 网格上的热尺度

对任意系数 $a_i$，将 $\sum_i a_i\delta_{t_i}$ 用时间光滑核逼近。其 $H^{-1}$ 范数平方趋于 $a^\top G a/2$，由 $(1+\omega^2)^{-1}$ 的 Fourier 逆变换得到。原路径二范数连续，故[双边谱界](TRANSFER_ZH.md)第二行取极限即得 (1) 首行。

## 2. 隐藏变动给出整个条件密度的平移得分

对任意向量 $v$，取实时间函数 $\phi$，要求 $\phi(t_i)=v_i$，使其 $H^1$ 范数最小。由 Green 函数或分部，
$$
 \phi(t)=\sum_j (G^{-1} v)_j e^{-|t-t_j|},\qquad
 \|\phi\|_{H^1}^2=2v^\top G^{-1}v .
$$
用纯零模变动 $\phi e_0$ 得到[热平移得分](TRANSFER_ZH.md)式 (3) 的 $M_\phi$，对任意 $F\in C_c^\infty(\mathbb R^n)$ 和有界 $\mathcal P$ 可测 $A$，
$$
 E[A\,v\cdot\nabla F(Z)]=(2D)^{-1/2}E[A F(Z) M_\phi],
 \qquad E|M_\phi|^2\le C v^\top G^{-1}v .
$$
先用紧支光滑时间核再按 $H^1$ 逼近，因该空间的点值连续，且鞅按二范数收敛。对 $A$ 先取有界非零模柱函数再用稠密性。取 $v$ 为坐标基方向及可数稠密测试组，得给定 $\mathcal P$ 的条件律沿每个坐标的分布导数都是该律乘平方可积函数。条件密度确实存在。逐条件律与小方差 Gaussian 卷积，卷积的梯度一范数由原分布导数的总变差一致控制。在每个有界球取局部一范数紧子列并用弱收敛辨认，得原律有密度。由上述分部，该密度的负对数导数沿 $v$ 正是 $E[M_\phi\mid Z,\mathcal P]/\sqrt{2D}$，条件 Jensen 给出 (1) 第二行。

## 3. 扣除可预测均值后的归一化熵

令 $U=D^{-1/2}G^{-1/2}(Z-E[Z\mid\mathcal P])$。前两行给 $E\|U\|^2\le Cn$ 及 $E\,\mathrm{tr}\,\mathcal I(U\mid\mathcal P)\le Cn$。对每个条件律使用标准 Gaussian 对数 Sobolev 不等式，取参考 $\gamma_n=N(0,I)$，得
$$
 E\,\operatorname{KL}(\mathcal L(U\mid\mathcal P)\Vert\gamma_n)
 \le \tfrac12 E\|\partial_U\log p(U\mid\mathcal P)+U\|^2
 \le Cn .
$$
此处 $p$ 表示条件密度。有限普通 Fisher 信息给平方根密度的弱导数，可用正则化平方根并取极限，故相对密度的平方根属于所需 Gaussian Sobolev 空间。由 KL 非负及上述二矩上界即得 $|h(U\mid\mathcal P)|\le C'n$，逆变换给 (1) 末行。等价地，平移到真实条件均值、协方差取 $DG$ 的 Gaussian 参考，平均相对熵至多 $Cn$。这个误差按观测次数增长，未证明条件律为 Gaussian，也未对可预测均值的慢时间尺度作假设。
