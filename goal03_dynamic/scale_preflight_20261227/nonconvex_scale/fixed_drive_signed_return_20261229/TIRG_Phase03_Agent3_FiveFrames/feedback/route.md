# 同时纳入跨历史均值平方的两线有号下界

这里接入 [同包两线证书](../competition/README.md) 和 [原非恒定乘子](../competition/mean.md)。只讨论其中固定宽度 12 的原子和。**把两线证书的正号推广到含跨历史均值差平方的部分未中心化回返。** 更深低历史自身的均值平方仍需保留。

## 1　对象与结论

沿用两线证书的全部物理条件、额外上游输入、$P=P_1$、$\mathcal A$、$W$、$P_W\ge R^{-M}$ 和 $T_W,T_W^f$，$m_R$ 为同一参照精度。取 $12\le w\le R^{1/4}\ell^{-6}$，另加 [增长外壳](shell.md) 的条件。取 $\mathcal G$ 为截至同一时刻 0 的 $(I-P_w)\psi$ 全历史，**本节至第 4 节不包含末段时间分岔**。第 5 节再放开末段。因此 $\mathcal G\subseteq\mathcal A$，而且全部指定的低荷 $X_r$ 在 $\mathcal G$ 中可测。设
$$
 m=E[P X\mid\mathcal A],\quad m_*=E[P X\mid\mathcal G],\quad
 d=m-m_*,\quad C=\operatorname{Cov}(P X\mid\mathcal A),\quad
 C_*=\operatorname{Cov}(P X\mid\mathcal G),
$$
均用工程坐标。对两线表内任一列及任一质量窗，下界记为 $\gamma$。则
$$
 \boxed{\liminf_R\frac{\alpha T_W(C+dd^*)}{\pi_{\rm circ}P_W}\ge\gamma,\qquad
        \liminf_R\frac{\alpha T_W^f(C+dd^*)}{\pi_{\rm circ} m_{\rm abs} P_W}\ge\gamma .}  \tag{13}
$$
例如 $\tau_0=-1$ 时 $c_A,a$ 和 $c_B,a$ 两列都保留相应的严格正下界。这里没有对跨历史均值项 $dd^*$ 本身先定号。还有
$$
 T_W^f(C+mm^*)=T_W^f(C_*)+T_W^f(m_*m_*^*)+
                       O(P_W R^{-1/2}\ell).                      \tag{14}
$$
常数掩码亦同。于是 [均值负部判据 (4)](../competition/mean.md) 可只检验更深历史的 $m_*$。仍不能对其自动判号。

## 2　对精细权保持相对误差

对每个固定 $r,l$，将 $z$ 求和后的高频矩阵只是乘子与移位压缩的复合，算子范有界，包括 $D^f$，且只有固定多个这样的矩阵。实化对称部分后逐个作 [跨历史分拆 (4)–(5)](README.md)，在物理估计中乘回 $R$。于是
$$
 \left|T_W^f(C+dd^*-C_*)\right|\le C P_W R^{-1}\ell^2,\qquad
 \left|T_W^f(m_*d^*+dm_*^*)\right|\le C P_W R^{-1/2}\ell .
 \tag{15}
$$
常数掩码相同。用到了 $|X_r X_l|\le |X_{q_+}|^2+|X_{q_-}|^2$。这些低系数和精细历史权在测试集中之后再乘入，不需要它们独立。异常费用由真径向矩、条件 Jensen 和 $P_W$ 的有限幂下界支付。由此即得 (14)。而 $T_W(C_*)=T_{W_*}(C_*)$ 且 $P_{W_*}=P_W$，$W_*=E[W\mid\mathcal G]$，对非恒定乘子亦同。

## 3　增长外壳后验下，固定宽度压缩的尖锐迹上界

仍需证明两线证书 §3 的矩阵价格对 $U_*=R^2 C_*$ 有效。其下界用的布朗得分只沿原宽度 12 壳移动，完整 $(I-P)$ 路径变分为零，因此粗权、粗相位和粗信息均适用。得分上界仍只有固定宽度壳的秩和投影力输入。**需要重证的是上界**
$$
 E[\omega\,{\rm tr}(M U_*)]\le\alpha^{-1}E[\omega\,{\rm tr} M]+o(R^2 E\omega) .         \tag{16}
$$
这里 $\omega,M$ 满足两线证书 §3 的条件，把可测性改为 $\mathcal G$。$M$ 作用在原宽度 12 壳上。仅用 (1) 的 $\kappa$ 会丢失正号。

以下将 [D-B04 第二轮 §2](https://github.com/starpacker/TIRG/blob/f6c6492179118655f0382ef18353f1039dac689d/reports/TIRG_BOUNTY_D-B04_worker/ROUND2_ZH.md) 的删噪构造改成**从粗历史预测初态启动**。记 $[\,\cdot\,]_p$ 为随机变量的概率 $p$ 范，$d_*=\sqrt{w/R}$。取 $T=(\log R)/(8C_0)$，$C_0\ge1$ 为全场单边界。此处 $T$ 只是证 (16) 的内部窗长。记 $\mathcal G_-$ 为 $-T$ 时粗信息。从 $Y_{-T}=E[\psi_{-T}\mid\mathcal G_-]$ 出发，同一全漂移和同一低噪声，仅删去窗内 $P_w$ 噪声。置 $e=\psi-Y$。则
$$
 [\|e_{-T}\|]_p\lesssim_p d_*,\qquad
 \left[\sup\|e\|^2+\int_{-T}^0\|(\psi+Y)e\|^2 ds\right]_p
 \lesssim_p d_*^2 e^{2C_0T}(1+T).
$$
第一式将 [增长壳 (2)](shell.md) 的每坐标 $p$ 范平方相加。第二式在 [D-B02 第一轮 (3)–(4)](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/REPORT_ZH.md) 的加权平方估计中保留初值，迹源 $\sigma^2 n\lesssim d_*^2$。因此各确定时刻 $[\|Y\|]_p\lesssim_p1$。

在增大壳上引入
$$
 dZ=A_s Z\,ds+\sigma P_w\,dW_s,\quad A_s=P_w b'(Y_s)P_w,\quad
 Z_{-T}=e_{-T}.
$$
写 $Z=Z^i+Z^n$ 为初态和窗内噪声两部分。给定 $\mathcal G_-$ 和窗内低布朗增量，演化算子确定且范数至多 $e^{-\kappa(s-u)}$。窗内低增量独立于全初态。因此对 $Z^i$ 的任意确定性行，按低增量先固定参数再用增长壳 (2)，有
$$
 [|\langle v,Z^i_s\rangle|]_p\le C_p\sigma e^{-\kappa(s+T)}\|v\|.
$$
特别地
$$
 [\|P Z^i_0\|]_p\lesssim_p R^{-1/2} e^{-\kappa T}.
$$
这是固定压缩的秩，若用整个增长壳的初态二范，上式可能过贵。$Z^n$ 给定上述信息后为中心高斯，协方差不大于 $I/(\kappa V)$。对 $Z$ 总和的各空间点及缩放导数用范数至多 $C\sqrt n$ 的评价向量，逐点并界于 $O(R^3)$ 个格点再用 Bernstein。取任意高固定矩得逐时
$$
 [\|Z\|_\infty+\|DZ\|_\infty]_p\lesssim_{p,\epsilon} d_* R^\epsilon
$$
对每个固定 $\epsilon>0$ 成立。

现令 $\widehat H$ 从 $Y_{-T}$ 的壳分量启动，以实际粗低路径 $L$ 解 $\dot{\widehat H}=P_w b(L+\widehat H)$。终值对 $\mathcal G$ 可测。$r=P_w\psi-\widehat H-Z$ 初态为零，按 [D-B02 第一轮 §3](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/REPORT_ZH.md) 的原式，由收缩与真三次差得
$$
 \|r_0\|\le C\int_{-T}^0
 \Big(\|Z\|_\infty\|(\psi+Y)e\|+
 \|Z\|_\infty^2(\|\psi\|+\|Z\|)+
 \|DZ\|_\infty(\|e\|+\|Z\|)\Big) ds .
$$
时间 Cauchy 和概率 Hölder 给 $[\|r_0\|]_p\lesssim_{p,\epsilon} d_*^2 e^{C_0T} R^\epsilon$，可先用较小的 $\epsilon$ 吸收对数幂。$d_*^2\le R^{-3/4}$，故这一项至多 $O_p(R^{-5/8+\epsilon})$，此处 $O_p$ 指固定概率 $p$ 范。选 $0<\delta<\min(1/8,\kappa/(8C_0))$，则
$$
 [\|P(\psi_0-\widehat H-Z^n_0)\|]_p=O_p(R^{-1/2-\delta}).
 \tag{17}
$$

最后设 $G_s=V\operatorname{Cov}(Z_s^n\mid \mathcal G_-,\text{窗内低布朗增量})$。与 D-B04 第二轮相同，令
$$
 E_s=P_w(9-K)P_w+\tilde g P_w M_{K Y_s}P_w,\quad A_s^0=A_s-E_s ,
$$
其中 $M_f$ 是乘法。$\operatorname{sym}A_s^0\preceq-\alpha I$。两壳交计数增厚到 $w$ 后为 $O(R^2w^2/|k|)$（$k\ne0$），$K$ 的零模为零。因此
$$
 [\|E_s\|_{\rm HS}]_p\lesssim_p
        (w/R)\sqrt n +\sqrt R\,w\lesssim_p\sqrt R\,w .
$$
比较 $A,A^0$ 的零初态 Lyapunov 解 $G,G^0$，源 $E_sG_s+G_s E_s$ 的迹范由 $2\sqrt n\|E_s\|_{\rm HS}/\kappa$ 控制，积分后
$$
 [\|G_0-G_0^0\|_*]_p\lesssim_p R^{3/2}w^{3/2}\le R^{15/8} O_p(1),\qquad G^0_0\preceq I/\alpha .
$$
对每个确定有界的固定壳矩阵，以 $P Z^n_0$ 作二次型，乘 $V$ 后与压缩迹的差的 $p$ 范为 $O_p(R)$，由条件高斯平方和展开。由 (17) 换回 $P(\psi_0-\widehat H)$ 的 $p$ 范费用为 $O_p(R^{2-\delta})$。先对有限种确定矩阵单独支付误差，再组合为依赖精细样本的有界系数，最后只对正半定 $M$ 用 $G^0_0$ 上界。因 $\omega\le C R\|\psi_0\|^2$ 且有有限幂下端，按 D-B04 第二轮式 (2) 的 Hölder 取充分高固定阶，即得加权 $o(R^2 E\omega)$。条件均值二次损失最优性以 $\mathcal G$ 为准，故由预测误差得到 (16)。没有把 $Z^n$ 视为给定实际粗低历史后的高斯。

## 4　交回两线证书

由 (16) 和原布朗得分下界，两线证书 §3–5 的矩阵几何适用于 $T_{W_*}(C_*)$，价格完全相同。非恒定乘子的误差仍只在原固定壳，按同一上界取 $M=I$ 即可。再用 (15) 便得 (13)。因此这一类跨历史差的平方即使与两线掩码负方向相关，也不能在上述正格内把协方差和它的联合回返抹零。相反，$T_W^f(m_*m_*^*)$ 尚无对应正号。没有声称完整非中心化两线回返、不同列合并或方向电影的 $J^2$ 竞争已验收。

## 5　允许末段任意模式分岔

现在令 $\mathcal A$ 在 $t$ 取值，$\mathcal G$ 只到 $s=t-T$，$0<T\le1$。$X,m_*,C_*,d$ 中的被预测量仍在 $t$。有以下加强。

* $T=o(1)$ 时 (13)、(14) 原样有效。
* 固定小 $T$ 时 (14) 成立，(13) 两个下端均可取 $\gamma-C T$，常数依赖固定参数窗和列，与 $R,T$ 无关。对任一严格正格，至少存在一个正的固定快窗仍保正。没有核定可用的具体数值长度。
* 此时 $X_r(t)$ 一般在 $\mathcal G$ 中未知。不能在 $T_W(C_*)$ 中单独将 $W$ 换成 $W_*$。若保留旧前缀投影，须对 $W\bar X_r X_l$ 整体作条件期望。

**证明。** (15) 在 $T\le1$ 仍成立，因 [跨历史文 (5)](README.md) 只增加有界因子，测试仍先取有限个确定矩阵再乘精细系数。因此 (14) 已得。剩下在两线证书 §3 对任一指定的正半定矩阵测试 $M$ 验证上下界。下界直接由 $C+dd^*\succeq C$，$M$ 与权都在精细历史 $\mathcal A$ 中可测。上界则转给 $C_*$，以下证明其增加至多 $O(TR^2 E\omega)+o(R^2 E\omega)$，其中 $\omega$ 满足两线证书 §3 的**精细**权条件。

设 $U_s=V\operatorname{Cov}(P\psi_s\mid\mathcal G)$。第 3 节其实给出对精细系数的点态上包
$$
 {\rm tr}(M U_s)\le\alpha^{-1}{\rm tr}M+\varepsilon_R,\qquad
 [|\varepsilon_R|]_p=O_p(R^{2-\delta})
 \tag{18}
$$
对某 $\delta>0$ 和每个固定 $p$ 成立。理由是条件方差矩阵点态不超过粗预测误差外积的条件期望。对该误差在 (17) 后的有限个确定模板逐个取 $\mathcal G$ 条件期望，Jensen 保留每项的 $p$ 范误差。主矩阵 $E[P G_0^0P\mid\mathcal G]\preceq P/\alpha$。然后才在各个样本上乘有界系数组装 $M$。此处无需将随机矩阵穿过条件期望。

对 $P$ 中每个实正交 Fourier 分量 $i$，$b_i$ 在 $\|\psi\|_4\le K_0$ 上有全场二范的一致 Lipschitz 常数。三次项用基函数上确界至多 $\sqrt2$ 和 $\|\psi\|_4^2$，主动项用 $\|D\psi\|\le\|\psi\|$。向该球作二范投影后，对于各确定 $s\le u\le t$ 有
$$
 \operatorname{Var}(b_i(\psi_u)\mid\mathcal G)\le C/V+\epsilon_{i,u},
 \qquad [|\epsilon_{i,u}|]_p=O(R^{-\infty}) .
$$
说明如何在此处去掉尾界的对数。先给定 $s$ 的全初态，按 [跨历史文 §1](README.md) 的布朗位移估计，条件方差至多 $C/V$。所余条件均值是 $\psi_s$ 的一致 Lipschitz 标量。用 [增长壳 (12)](shell.md) 代入 [D-B02 第二轮 §9 的线性倾斜](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/ROUND2_ZH.md)。具体地，归一 Lipschitz 常数至 1、截帽在 $R$ 后，以 $1+R^{-2}(F-E_{\mathbb Q}[F\mid\mathcal G])$ 倾斜；同步差在任一低事件上的时间平均给辅助条件方差在该事件上的积分至多 $C/V$ 乘事件概率加超多项式小量。初格、倾斜及 (12) 的例外费用均允许除以 $R^{-2}$。停下似然的括号至多 $C\ell^4 R^{-19}$，故除超多项式小例外外似然在 $[1/2,2]$。真方差用辅助中心作比较，转回后只改常数。取超界事件本身，增大常数即得上述条件方差上包。去截帽和去球投影由径向尾及条件 Jensen 付，例外处的各固定矩至多多项式。估计逐 $i,u$ 一致，无需对连续时间作并界。

写 $P\psi_t=A+D$，其中 $A=P\psi_s+\sigma P(W_t-W_s)$，$D=\int_s^t P b(\psi_u)du$，这里 $W_u$ 指原布朗噪声。由独立增量 $V\operatorname{Cov}(A\mid\mathcal G)=U_s+2T P$。由逐分量估计和时间 Cauchy，
$$
 V{\rm tr}\operatorname{Cov}(D\mid\mathcal G)\le C R^2 T^2+\varepsilon'_R,
 \qquad [|\varepsilon'_R|]_p=O(R^{-\infty}) .
$$
对两个条件中心向量的联合协方差先作点态矩阵压缩，迹交叉不超过两个压缩迹几何平均的两倍。这个纯矩阵不等式容许 $M$ 在精细历史后选取。由 (18)、$\|M\|_{\rm op}\le C$ 以及精细权下的 Hölder，
$$
 E[\omega\,{\rm tr}(M V\operatorname{Cov}(P\psi_t\mid\mathcal G))]
 \le\alpha^{-1}E[\omega\,{\rm tr}M]+O(TR^2 E\omega)+o(R^2 E\omega).
$$
[跨历史文 (5)](README.md) 的联合迹换回 $R^2(C+dd^*)$ 仅增 $O(R\ell^2 E\omega)$，先对有限个固定模板使用该式。故原几何定价中所有正部继续用原下界，负部及插值修正的上界多付 $O(T)$。固定模板个数、固定插值网及 $P_W/2\le E\omega\le P_W$ 使总额仍为 $O(T)$。原非恒定乘子的中心误差同理由正迹上包支付。证毕。这里的 $T$ 是快时间，不能把原工程帧距 $.004$ 跨尺度地当成这样的固定小窗。
