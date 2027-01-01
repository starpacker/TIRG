# 连续时间逼近的查新与三项推论

## 优先权判断

在查到的原文中，未见把以下三点合在同一结论中的先例。对任意标准 Borel 平稳离散链，用齐次纯跳链扩充有限相位，投影后每个固定离散窗 TV 收敛，同时**含相位的采样隐边 KL** 收敛到原 KL，各个近似模型路径率有限。由此得到的正容差两类下确界相等也未见同式。适合只对这一组合提出贡献。有限表可实现性、Poisson 回放、混合和按采样边收费各有独立前史。

- [Ahmet Duman，Hexagon 2612.13543v1](https://hexagonmath.org/pdf/2612.13543v1)，定理 1、§2.2 最末段、§2.3。连续时间、随机连续的给定记录，费用为完整路径率。对全部时间列表的有限跳模型逼近，先把 $\delta\downarrow0$ 的网格上的预测表压成有限链，再取发生器 $(K-I)/\delta$。路径成本等于网格边 KL 除以网格宽度。用真记录随机连续性证明回放时刻偏移无害。在有限字母和 càdlàg 记录下涉及整段路径的 TV 收敛。这里固定单位步长的任意离散 $K$ 不自带越来越细的相容根，其采样扩充态 KL 也不能用那里的一致路径费用处理。
- [Scott Schubr，LO-2026-0833 v1](https://research.luminaryoddities.org/LO-2026-0833/v/1/files/Schubr-Finite-Observations-of-Markov-Jump-Chains.pdf)，定理 1.1、引理 3.1、3.2、定理 3.3。有限字母、固定有限实数时刻列表，对可平稳延拓表的相对内部，有限不可约连续时间跳链可精确实现，且非对角率可全正。圆周着色、Poisson 时钟、独立刷新和其逆映射都有明确先例。其判据没有控制实现的采样 KL，§7–8 按完整路径收费。另见 [LO-2026-0849，定理 1.1–1.2](https://research.luminaryoddities.org/LO-2026-0849/v/1/read) 的固定精确观测下路径率不达下确界、[LO-2026-0854，定理 1.1–1.2](https://research.luminaryoddities.org/LO-2026-0854/v/1/read) 的离散与连续表征状态数。
- [Aznagulov，arXiv:2609.14623v2，§1、定理 A、B](https://arxiv.org/html/2609.14623v2) 固定精确连续时间记录，有限跳链的完整熵率与架构代价。以上按研究预印本看待。
- [Davies，Embeddable Markov Matrices，§1、定理 13](https://arxiv.org/pdf/1001.1693) 的同维矩阵嵌入或逼近不允许这里的投影。[Owen、Kolchinsky、Wolpert，定义 1–3、定理 8](https://arxiv.org/pdf/1709.00765) 的隐藏辅助态与极限嵌入针对外控、时间非齐次协议，在始末用主子矩阵实现指定转移，可依赖初态分布。[Wolpert 等](https://arxiv.org/pdf/1708.08494) 同样使用非齐次主方程。未给平稳齐次各窗口和采样边费用的结论。
- [Rao、Teh，MCMC for continuous-time discrete-state systems，§2.3](https://www2.stat.duke.edu/~var11/pubs/nips2012_raoteh.pdf) 的均匀化用于已有连续跳过程的后验采样。[Stroboscopic measurements in Markov networks，§4.1 式 (36)](https://arxiv.org/html/2412.15642v1) 明确比较 $D_h/h\le S$，对同一已采样网络研究相容生成元和路径率估计。不能由此推出扩维后采样 KL 可保。
- 查了联合精度、次高斯参数、相邻三帧 TV 的最坏成本，未见相同陈述。可逆三帧无约束最坏情形有 [Eve 定理 15、式 (36)](https://maciejnowicki-hyperintelligence-eve.com/paper/23844222-naelui-ihyora-reflection-positivity-without-a-stationary-symmetric-markov-extension/paper.pdf#page=22) 的直接下界和四环。其他检索缺口同前，尤其 Zhang、Fathi、Douglas 与 Mghirbi、Jiang、Blaschke 等独立 Zenodo 原稿尚未直接核到，Duman §1.3 及 §2 的交叉引用不足以排除其竞争。

已发表版本另见 [Owen 等，New J. Phys.](https://doi.org/10.1088/1367-2630/aaf81d)、[Rao 与 Teh，NIPS 2012](https://proceedings.neurips.cc/paper_files/paper/2012/hash/6da37dd3139aa4d9aa55b8d237ec5d4a-Abstract.html)、[Bauer、Seifert、van der Meer，J. Phys. A 58, 125001](https://doi.org/10.1088/1751-8121/adbc52)、[Berend、Kontorovich，ECP 18(3)](https://doi.org/10.1214/ECP.v18-2359)、[Schlemm，J. Theor. Probab.](https://doi.org/10.1007/s10959-014-0564-x)。本文的式号、定理号按链接的公开版本。

## 推论一，去掉三帧可逆性后的精确最坏值

这是本次比较推导的结果。令 $\Psi(z)=2\sqrt z\,\operatorname{artanh}\sqrt z$。对所有可平稳延拓三帧律取上确界，字母表允许至少三个符号。只收采样费用，按[采样代价等价定理](EMBEDDING_ZH.md)的候选类，则

$$
\sup_P C_{\rm ct}(P,\epsilon)=\sup_P C_{\rm d}(P,\epsilon)
=\Psi\!\left([2\sqrt{1-\epsilon}-1]_+^2\right),\quad 0<\epsilon\le1 .
$$

上界仍为双向移位。只计连续两次正移成功，取 $p=\max(1/2,\sqrt{1-\epsilon})$，则 $p^2\ge1-\epsilon$。下界取均匀随机起点的三态定向轮转 $0\to1\to2\to0$。候选端点应分别为中心符号减一、加一，模 3。给定中心隐态和中心读数，这两个事件的条件概率记为 $a,b$。令 $t$ 是过去核与未来核在该中心隐态的 TV，含读出后 TV 只会下降。由于两个指定符号不同，$a+b\le1+t$。条件独立和 Cauchy 给

$$
1-\epsilon\le Eab\le E(1+t)^2/4\le(1+\sqrt{Et^2})^2/4 .
$$

平稳性使正反两个方向的总 KL 相同。条件对称 KL 的半和至少 $2t\operatorname{artanh}t$，由 Hahn 集上二分、对固定概率差最小化二项 KL 半和得到。$\Psi$ 递增凸，故 $D\ge\Psi(Et^2)$。额外输出可先压成三类。该证法与 [PC-90064 评议 #1140](https://github.com/OpenRSI-Foundation/physics-commons/issues/1140) 的对称二项 KL 估计相通。三态例中混合轮转精确达到。连续候选用嵌入传递下确界。零成本最坏阈值由可逆的 $1/2$ 变为 $3/4$。

## 推论二，有限字母内部表甚至可令容差为零

对有限字母、连续整数窗口、可平稳延拓表集合相对内部的目标 $P$，新嵌入引理联同 Schubr 的定理 1.1 给 $C_{\rm ct}(P,0)=C_{\rm d}(P,0)$，右侧和左侧均可限为有限隐藏。连续模型甚至可要求不可约、非对角跳率全正。下列是据两者合推，Schubr 未陈述费用结论。

先把随机读数并入离散隐藏状态，平稳边 KL 不变。取包含读数的递增有限分割生成全体可测结构。有限核 $E_jKE_j$ 是条件平均，平稳边 KL 由数据处理不增。条件期望 $E_j$ 在 $L^2(\pi)$ 强收敛于恒等，有限窗口的字概率是标签乘法算子与核的有限交错乘积，遂逐字收敛。用新引理得到有限纯跳模型，表 $P_n\to P$，上极限成本不超过原候选。删除零稳态质量的隐状态。

对连续整数采样表，可平稳延拓集合恰为前 L 帧与后 L 帧的边缘相等并满足概率约束的多面体，充分性用有限记忆转移核，另加均匀相位即可作连续时间平稳延拓。取固定有限个相对内点表，凸包含 $P$ 的相对邻域。每个用 Schubr 定理 1.1 选一个有限跳模型，故整个邻域里的表可用静态标签混合达到且成本一致有限。令 $\alpha_n\downarrow0$，$\|P_n-P\|=o(\alpha_n)$，则 $[P-(1-\alpha_n)P_n]/\alpha_n$ 在该邻域中。混入这张修正表，按权重 $\alpha_n$，即可精确命中 $P$，上极限费用不变。

若要求所有非对角率正，先把方括号的 $P$ 换成 Schubr 引理 3.2 的 $R_{-\gamma_n}P$，$\gamma_n>0$ 且 $\gamma_n=o(\alpha_n)$。最后在整个混合链加入以速率 $\gamma_n$ 按稳态独立刷新的跳变，表恰好回到 $P$。一步边律成为原边律与稳态乘积律的凸组合，KL 不增。整个结论局限于有限表相对内部，可与二态必翻转的边界反例并列。

## 推论三，带 K 约束的可逆三帧离散最坏值可做到加性常数

这也是本次比较推导，**针对全体可逆目标的上确界，不是固定 M2**。令 $M$ 是所有标准 Borel 的 $N$ 站可平稳延拓、可逆三帧律及所有逐站 $|A|\le B$ 的离散 $C_{\rm d}(P,\epsilon,K)$ 的上确界。设 $B,K>0$，$0<\epsilon<1/2$，定义
$$
x=2B^2N/K,\quad s=\sqrt{1-2\epsilon},\quad \ell=\log((1+s)/(1-s)).
$$
则
$$
\max\{s\ell,\,(1-\epsilon)x-4-\log3\}\ \le M
\ \le (1-\epsilon)\max\{x,\ell\}.
$$
由于 $(1-\epsilon)-s=(1-s)^2/2$，两界相差绝对常数。若 $x\le\ell$，下界 $s\ell$ 可精确达到。

**上界**　双向移位的正反概率比取 $e^L$，$L=\max(x,\ell)$，$p+q=1$，$\alpha=p-q$。用 [Berend、Kontorovich 定理 4](https://arxiv.org/pdf/1210.3248) 或 [Schlemm 式 (1.1)](https://arxiv.org/pdf/1405.4496) 的 Kearns–Saul 不等式。给定录像隐藏状态及当前读数，未来任意单位投影只有两个值，间距至多 $2B\sqrt N$，条件方差代理至多 $2B^2N\alpha/L\le K$。两步改变方向的概率 $a=2pq\le\epsilon$，成本至多 $\alpha L$。再以静态标签保留此模型的权重 $(1-\epsilon)/(1-a)$，其余用常值零耗散模型，条件代理不增加，TV 至多 $\epsilon$。费用至多 $(1-\epsilon)\alpha L/(1-a)\le(1-\epsilon)L$。若 $L=\ell$，直接得 $s\ell$。

**下界**　取均匀四相位 $(+,+,-,-)$ 在每站完整重复，$A$ 输出端点符号乘 $B$，若额外字母存在则作有界截断。四环二步相关给第一项。给定中间隐态和当前读数，令 $Z^\pm$ 为相应端点的 $N$ 站特征平均再除以 $B$，$m=E Z^+$。写 $p_y=P(Z^-=-y)$、$g_y=P(Z^+=y)$，$y=\pm1$，全为条件概率。端点相反且二者极值的事件命中真律概率 1，故 $E\sum p_y g_y\ge1-\epsilon$。按这两个极值和其余三分，数据处理与三分类熵上界给
$$
D\ge E\sum_y p_y(-\log g_{-y})-\log 3 .
$$
令 $t=(1-ym)/2\in[0,1]$。条件次高斯给 $g_y\le e^{-xt^2}$、$g_{-y}\le e^{-x(1-t)^2}$。对所有 $x,t$，
$$
x[e^{-xt^2}-(1-t)^2]\le4 .
$$
当 $t\ge1/2$ 由 $xe^{-xt^2}\le 4/e$。否则用 $e^{-xt^2}\le1/(1+xt^2)$，通分后分子至多 $2xt-(xt)^2/4\le4$。代入得第二项。此推导不要求候选也将所有站点同步。**不直接传到受条件次高斯约束的连续类**，一般嵌入只保 TV 与采样 KL，未保证逐隐藏状态条件集中。

**补充工具**　对取值区间长 $d$、在某一点有质量至少 $1-r$ 的变量 $X$，$0<r<1/2$，中心化后的次高斯代理可取 $d^2(1-2r)/(2\log((1-r)/r))$。归一化令该点为零，区间为 $[-a,1-a]$。将 $X$ 写成 $(1-a)X_+/(1-a)+a(-X_- /a)$ 的凸组合（端点权零时删去）。两分量各在 $[0,1]$ 或 $[-1,0]$，非零概率至多 $r$。取指数函数割线后各自受均值不超过 $r$ 的中心 Bernoulli 或其相反数控制，再用 Kearns–Saul 和凸性即可。此项可改进[联合尺度](TRADEOFF_ZH.md)中的粗常数，论文本身不涉及三帧问题。
