# 跨历史均值反馈与真实零模协方差

**结论。** 设同一前向驱动臂的两个低历史只共享更深低场在过去某时刻 $s$ 以前的前缀。外侧新增 $O(R^2 w)$ 个模可在整个过去不同，$s$ 后允许全部模式的低历史不同。对给定这一粗前缀后按真实条件律抽取的历史，普通物理二次源的精细条件均值 $Q_0$ 相对粗前缀均值的涨落，在 $t-s=O(1)$ 物理快窗内为 $O_{L^p}(R^{-3/2})$，任意固定 $p<\infty$。同时得到适合稀有电影标记的尾界，及不丢失有号抵消的协方差分拆。共同前缀本身在不同样本间的协方差保留。第 5 节将同一定理直接用于协作者最新的真实零模反馈。[两线应用](route.md) 则在原两台相机上证明，保留跨历史均值差平方后，中心协方差与该平方的联合回返仍有同样的正下界。

## 1　允许低历史分岔

沿用 [增长外壳](shell.md) 的原模型、质量窗和全局壳收缩假设，包括
$$
 s_{\rm fast}=R^2 t_{\rm eng}=9t_{\rm phys},\qquad
 \sigma=\sqrt{2/V},\qquad V=R^3,\qquad
 1\le w\le R^{1/4}/\log^6(eR).
$$
以下 $s\le t$ 为该单位下的两个确定时刻，$T=t-s$，$\ell=\log(eR)$。令 $P_1$ 是被研究的原固定厚度最外壳，$P_w$ 是包含它的增长外壳，两者各满足增长壳文 (1)。设
$$
 \mathcal G=\sigma\{(I-P_w)\psi_u:u\le s\},\qquad
 \mathcal F=\sigma\{(I-P_1)\psi_u:u\le t\}.
$$
显然 $\mathcal G\subseteq\mathcal F$。若作有限臂混合，两个信息集都包含真实前向臂标签，反放时先换回前向物理时刻。两者都是数学分析的真连续历史。下面所有标量结论还允许把 $\mathcal F$ 扩充为任意包含 $\mathcal G$ 的信息。没有假定原电影观测能读到 $\mathcal G$ 或 $\mathcal F$。

令 $Q=f(\mathcal G,\psi_t)$ 为实标量，关于末态全场二范一致 $L$-Lipschitz，先减去 $\mathcal G$ 已知偏移。典型例子为确定性原锐切掩码的普通物理二次、低高交叉和 [零模有号反馈](../../tirg_actual_R3_zero_mode_source/FEEDBACK_REPORT.md)。只需在 $\|\psi_t\|_4\le K$ 的固定大球内 Lipschitz，球外的 $Q$ 有至多多项式增长的各固定阶概率矩。可先向该闭凸球作二范度量投影，恢复原量时用真实四次势尾。下列估计都允许另加 $O(R^{-\infty})$ 的绝对误差。若系数本身依赖较细历史而非粗前缀，须证明整个测试的正则性或另付系数差。

令 $C_0\ge1$ 为 [D-B02 第一轮 §2](https://github.com/starpacker/TIRG/blob/6352a3cbe4609d9a0279da88e6df473e10a11847/reports/TIRG_BOUNTY_D-B02_worker/REPORT_ZH.md) 证明的全场单侧 Lipschitz 上界，即 $\langle x-y,b(x)-b(y)\rangle\le C_0\|x-y\|^2$。它不依赖 $R$，可为正。写
$$
 a_T=\sigma e^{C_0T},\qquad Q_* =E[Q\mid\mathcal G],\quad Q_0=E[Q\mid\mathcal F].
$$
以下取 $0\le T\lesssim\log R$。对 $D=Q-Q_*$ 或 $Q_0-Q_*$，
$$
 \|D\|_{L^p}\le C_p L a_T,\qquad
 P(|D|>C_A L a_T\ell)\le e^{-A\ell^2}                           \tag{3}
$$
对任意固定 $p\ge1,A>0$ 成立。这里 $L>0$ 取常数或多项式尺度。球外的恢复对概率只增加指数小误差，可以预增 $A$ 吸收。特别地，$T=\varepsilon\log R/C_0$ 仅增加 $R^\varepsilon$。一对共享 $\mathcal G$ 且给定它后各有正确条件边际的历史，对两个 $Q_0$ 的差有同阶上界，不要求两者条件独立。不存在对任意两条指定路径的逐点小量承诺。

**证明。** 给定 $s$ 时完整过去，以同一未来噪声耦合不同初场，末态映射的初态 Lipschitz 常数至多 $e^{C_0 T}$。给定同一初场，若布朗驱动增添 Cameron–Martin 位移，导数为 $v$，则由同一单边界，
$$
 \|\Delta\psi_t\|\le\sigma\int_s^t e^{C_0(t-u)}\|v_u\|du
 \le \sigma\left(\frac{e^{2C_0T}-1}{2C_0}\right)^{1/2}\|v\|_{L^2[s,t]}.
$$
这给 $Q$ 减去给定完整过去均值的高斯集中，尺度至多 $L a_T$。为避免对随机初态应用无限维延拓，可固定初场及已知系数，用分段线性布朗插值。每个网格是独立标准正态向量，标准化增量的欧氏范恰为插值位移导数二范，故有限维高斯 Lipschitz 集中一致成立。插值路径一致收敛，减去加性噪声后的常微分方程在有限时间局部连续，单边界与零比较排除爆炸。先截有界测试再取极限，或以一致高斯尾和中位数收敛换回均值。此估计条件于 $s$ 以前的全部实际过去。

该完整过去均值就是 $(P_T f)(\mathcal G,\psi_s)$，$P_T$ 为原全场前向半群，已知系数保持不变。给定 $\mathcal G$ 后只有 $P_w\psi_s$ 未知，刚证的初态灵敏度允许在 [增长壳定理 (2)](shell.md) 中取 $L e^{C_0 T}$-Lipschitz 测试。两差相加得 $Q-Q_*$ 的 (3)。最后 $Q_0-Q_*=E[Q-Q_*\mid\mathcal F]$。矩用 Jensen，尾可先在两倍内层阈值截断，再对余项用条件 Jensen、Cauchy 和 Markov，预先把内层 $A$ 取得足够大。证毕。

## 2　未中心化回返中均值平方与协方差的抵消

取 $x=P_1\psi_t$，任一 $\mathcal G$ 可测对称压缩 $M$。令
$$
 m=E[x\mid\mathcal F],\quad m_*=E[x\mid\mathcal G],\quad d=m-m_*,
 \quad C=\operatorname{Cov}(x\mid\mathcal F),\quad C_*=\operatorname{Cov}(x\mid\mathcal G).
$$
对 $Q=x^\top Mx$ 恰有
$$
 Q_0-Q_* = 2m_*^\top M d
   +\operatorname{tr}\big[M(C-C_*+dd^\top)\big].                 \tag{4}
$$
**保留最后三项在同一个迹内。** 设 $n_1=\operatorname{rank}P_1=O(R^2)$。除 $e^{-A\ell^2}$ 例外，
$$
\begin{split}
 |2m_*^\top M d| &\le C_A a_T\ell,\\
 \|d\|^2 &\le C_A n_1 a_T^2\ell^2,\\
 |\operatorname{tr}[M(C-C_*+dd^\top)]|
 &\le C_A \sqrt{n_1}\, a_T^2\ell^2 .                            \tag{5}
\end{split}
$$
第一式是 (3) 对粗历史所选方向应用，$\|m_*\|$ 由径向尾及 Jensen 控制。第二式是每坐标的 (3) 并界，且 $\|x-m_*\|$ 同样不超过 $C_A\sqrt{n_1}\,a_T\ell$。最后的迹恰是 $(x-m_*)^\top M(x-m_*)$ 在两个信息集之间的条件均值差。先把 $x-m_*$ 投影到该半径的球，使用新 Lipschitz 常数 $2C_A\sqrt{n_1}\,a_T\ell$ 在 (3) 中再算一次，去截断费用按同一尾估计支付。零秩时三项均为零。

在 $T=O(1)$，均值平方本身的变化可含 $O(R^{-1}\ell^2)$ 的二次部分，联合迹只有 $O(R^{-2}\ell^2)$。因此把 $dd^\top$ 与协方差改变量先分别取上界会损失一幂。若 $x$ 改为整个增长壳，(4)–(5) 中 $n_1$ 换成其真实秩即可。对低高交叉则直接将全场二次压缩写成对称块矩阵。任意有限组确定荷线及其复共轭可先按符号求和，按总算子范重新归一。维数依赖的额外系数仍须乘回。

## 3　原电影和 $J^2$ 的价格

写 $D=Q_0-Q_*$，或只取 (4) 中联合迹。相应阈值 $b$ 取 (3) 或 (5) 的上端。对任意原观测 cut $\mathcal C$，标记 $|U|,|W|\le1$，有
$$
 \left|E[U\operatorname{Cov}(D,W\mid\mathcal C)]\right|
       +|E[UWD]|
 \le 2 b\|U\|_2\|W\|_2+O(R^{-\infty}).                         \tag{6}
$$
直接截断 $D$，条件 Cauchy 及二阶小余项即得。$U$ 不必在 cut 已知。对任意从一个信息集起步的连续读数分解或真实低历史增长，记 $u_r=E[U\mid\mathcal H_r]$，$D_r,W_r$ 同理。还可得
$$
 E\int |u_r|\,d|\langle D_\cdot,W_\cdot\rangle|_r
 \le 2b\|U\|_2\|W\|_2+O(R^{-\infty})                             \tag{7}
$$
这里限于连续条件鞅，括号的绝对值表示全变差。对 $D$ 的有界截断，任一停时后剩余条件括号至多 $b^2$，对 $|u_r|^2$ 作层积分并用 Doob，再作 Cauchy。未截断余项用 $|u_r|\le1$ 和余项二范。详见 [上一轮的增益证明](../../TIRG_Phase03_Agent3_Joint/mean/noisy.md)。若 $\mathcal H_r$ 从 $\mathcal G$ 增长到 $\mathcal F$，该 $D_r$ 正好给 $Q$ 在这一段的精细化增量。若改用原相机，(7) 给替换后增益的误差，不要求相机和 $\mathcal G$ 嵌套。不同曝光可按各自前向时刻使用这些结论。

按 [固定臂约定](../../TIRG_Phase03_BOUNTIES_20261229/integration/FIXED_ARM_JB_CONVENTION.md)，取两个方向标记时，乘积范数可上界为 $J_B^2$，一部符号一部方向才可用 $p_BJ_B$，臂混合另计固定常数。由此，**对于恰有该形式的项**，在 $T=O(1)$ 和工程二次归一化 $R Q$ 下，新分岔部分的两方向费用是
$$
 O(J_B^2 R^{-1/2}\ell),\quad
 \text{若仅余联合迹则为 } O(J_B^2 R^{-1}\ell^2).
$$
若 $p_B,J_B$ 有独立的有限幂下界，前者在 $J_B/p_B=o(\sqrt R/\ell)$ 时小于 $p_BJ_B$ 主阶，后者只需 $J_B/p_B=o(R/\ell^2)$。这里只是比较已提取的项，既没有预设这两个比值，也没有给旧前缀上的两方向项补一个符号标记。依赖较细历史的路由权若能放在 $U,W$ 中，可保留；若在 $M$ 内随精细信息改变，则 (5) 需另证，不能对 $M$ 事后取上确界。

## 4　全记忆的衰减核

允许以质量至多 $C e^{-\lambda u}du$ 的确定性核积分不同前缀深度 $u=t-s\ge0$，$\lambda>0$ 固定，测试为上述普通物理二次，$\mathcal F$ 固定。对 (6) 中的两项先按每个 $u$ 计算再作积分。取 $u_*=(3/2)\log R/C_0$。在 $[0,u_*]$ 上用 (3)，在 $[u_*,\infty)$ 上用普通径向尾和 Jensen 给 $O(1)$ 截断。积分后的 $b$ 可取
$$
 C\ell^2 R^{-\frac32\min(1,\lambda/C_0)} .                       \tag{8}
$$
这给任意固定指数衰减快核一个正幂。单独的 $u=.004R^2$ 时距没有这种积分权，不能直接用 (8)。粗前缀本身的均值在两历史间若仍不同，必须保留
$E[U\operatorname{Cov}(Q_*,W\mid\mathcal C)]$
或实际相应的有号回返。

## 5　零外场固定驱动的临界必要条件

以下在真实正驱动臂，完全保留协作者 [线性反馈](../../tirg_actual_R3_zero_mode_source/FEEDBACK_REPORT.md) 和 [三次条件平稳](../../TIRG_Phase03_BOUNTIES_20261229/integration/B06_CUBIC_FEEDBACK_REQUIREMENT.md) 的同一有号组合。令 $q$ 是零模，$\eta=\psi-q$，$A=\int\eta^2,\ G=\int|D\eta|^2,\ C_3=\int\eta^3$，
$$
 F=g(G-EG)-q(A-EA)/6-C_3/18,\quad m_q=Eq,\quad S=\operatorname{Var}q .
$$
在 $\|\psi\|_4\le K$ 上，$q,F$ 均关于全场二范一致 Lipschitz。因 $D$ 二范算子界为 1，三次项的导数按 $\|\eta\|_4^2$ 控制。令横线表示对 $\mathcal G$ 条件均值，(3) 对 $q,F$ 分别成立。故
$$
 \operatorname{Cov}(q,F)=\operatorname{Cov}(\bar q,\bar F)+O(a_T^2),
 \qquad \operatorname{Var}\bar q=S-O(a_T^2).                     \tag{9}
$$
特别地在 $VS\to\infty$ 的候选族，可取 $T=\zeta\log(VS)/(2 C_0)$，$0<\zeta<1$，仍有 $a_T^2/S=O((VS)^{\zeta-1})\to0$。若满足协作者稳定性不等式的全部前提、从而要求 $\liminf\operatorname{Cov}(q,F)/S\ge .0097$，则同一个阈值必须由 $\operatorname{Cov}(\bar q,\bar F)/S$ 实现。此处没有把已有的有限 $R=3$ 数值外推。

再设 $P_3=W^3-\alpha W^2-\beta W-\gamma$ 是 $W=q-m_q$ 在真稳态下消去低次项的首一多项式，$M_3=E P_3^2$。按协作者给定的形状窗，标准化矩至六阶有界，标准化二阶 Gram 一致非退化，且 $M_3\gtrsim S^3$。于是 $\alpha=O(\sqrt S),\ \beta=O(S)$。由条件期望二范最优性，比较 $P_3(W)$ 与 $P_3(\bar W)$，对三次差的三个因子用六范 Hölder，得
$$
 \|P_3-\overline{P_3}\|_2\le C S a_T,\qquad
 \left|E[P_3F]-E[\overline{P_3}\,\bar F]\right|\le C S a_T^2.   \tag{10}
$$
最后一式来自两个条件残差相乘。$\overline{P_3}$ 保留了条件二、三次矩，并未将它等同 $P_3(\bar W)$。实际平稳式为 $E[P_3 F]=M_3/18-(3S-\beta)/V$。故若 $VS^2\to\infty$，可取 $T=\zeta\log(VS^2)/(2 C_0)$，此时
$$
 \boxed{\ E[\overline{P_3}\,\bar F]/M_3\longrightarrow 1/18\ } .
$$
这把必须产生线性和三次补偿的对象缩小到更早、更深的低场前缀。将 $T$ 取为上述增长窗时，在适用质量族中也允许所有模式于末窗分岔。尚不能证明旧前缀反馈小、符号不对或临界族不存在。单独 $\xi\to\infty$ 不自动推出 $VS$ 或 $VS^2$ 的条件。没有引入新物理轨迹、改变相机预算或给 Gate D 作通过判定。

## 复核

运行 python3 -B check.py。脚本用有理算术检查末端有号抵消、真实条件投影的代数、幂次和各个估计中保留的误差因子。所有小例子只检验推导，不作为原模型的物理数据。
