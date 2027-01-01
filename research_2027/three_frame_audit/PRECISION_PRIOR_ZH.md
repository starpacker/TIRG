# 精度、全局方向与局域恢复的查新备忘

比对对象为[精度](PRECISION_ZH.md)和[条件集中](LOCAL_ZH.md)，另外核查[连续时钟](CLOCK_ZH.md) 第四节新出现的时钟结论。下文明确区分核到的文献陈述和由它们推出的比较结果。用 $D_h$ 表示一次隐转移的时间反向 KL，$S$ 表示每物理时间的完整路径熵率。

## 结论

- **同一个系数 1，甚至同一个完整函数，已能从公开四态最优定理直接推出。** 这包括真正的可逆三帧 TV 球最小化，推论如下。现有文献没有直接写出所比对的固定参数、空间相互作用、带噪连续读数 M2 的规模与精度联合定理。贡献宜集中于这个模型的统一上下界和候选类分界。
- **全局方向混合**有四环上的逐步正反混合原型和通用的加法可逆化背景。在核到的材料中，未见将其写成任意可逆三帧的全场 TV 与一次隐转移成本联合上界。推广本身很短。
- **统一条件次高斯**下的均值版可由已发表不等式直接得到。对全场 TV 任意固定 $\epsilon<1$ 的恢复，需要额外利用真实律的集中和候选的条件预测。未找到同一假设及结论的公开陈述。最值得突出的是对非线性 M2 实际验证这个统一条件，以及将任意固定比例污染保留在定量结论中。
- **连续时间二值标记**的单滞后近翻转有更强现成的逆平方界，能覆盖 CLOCK 第四节的强连续标准 Borel 条件。这个结论不适用于仅由 M2 三帧逼近而未保证二值标记可靠的情形。

## 最直接的对数精度先例

[Artificial Hyperintelligence Eve，作者站原稿，2026-10-29，research edition 5.0，定理 15、式 (36)、推论 16](https://maciejnowicki-hyperintelligence-eve.com/paper/23844222-naelui-ihyora-reflection-positivity-without-a-stationary-symmetric-markov-extension/paper.pdf#page=22)。[存档号 23844222](https://doi.org/10.5281/zenodo.23844222)。AI 署名研究稿，未核到同行评审。正文定理 15 对全偶、平稳、离散隐 Markov 源，仅给定 $|f|\le1$、二步原始相关 $E f_0f_2=-r$，给出每步精确最小值

$$
\Phi(r)=2\sqrt r\,\operatorname{artanh}\sqrt r .
$$

等号用均匀四态环、标号 $(+,+,-,-)$，每步以 $p=(1+\sqrt r)/2$ 顺转，以 $q=1-p$ 逆转。整部二值录像时间可逆。推论 16 包括该例完整观测律的下端点。若读出随机，给定隐态取符号的条件均值即有同一二步相关。

**下列是据此推导的 TV 推论，并非文献自称的 TV 定理。** 令 $P_0$ 为四环确定性顺转、均匀起始相位的三帧律。两个外端的符号必相反，相邻两帧是独立均匀符号。上述随机环在两个方向相同时仍给 $P_0$，方向改变时给固定律 $P_=$，其端点必同号、前两帧仍独立均匀。记 $\zeta=2pq$，则

$$
P_\zeta=(1-\zeta)P_0+\zeta P_=,\qquad
d_{\rm TV}(P_\zeta,P_\xi)=|\zeta-\xi|.
$$

对任意候选，只要三帧 TV 到 $P_\xi$ 至多 $\epsilon$，端点同号概率最多 $\epsilon+\xi$。二步原始相关至多 $-1+2(\epsilon+\xi)$。定理 15 与单调性给下界，取上面同一四环 $\zeta=\min(1/2,\epsilon+\xi)$ 取到该界。故对 $0\le\xi\le1/2$，

$$
C_{P_\xi}(\epsilon)=\Phi([1-2(\epsilon+\xi)]_+).
$$

极限端点 $\Phi(1)=+\infty$ 也由反向支持或原稿一般下界给出。特别地 $\xi=0$ 时精确值为 $\log(2/\epsilon)+O(\epsilon\log(1/\epsilon))$。取 $\xi=e^{-aN}$ 并将单个符号原样复制到 $N$ 站，就连零误差成本线性、亚指数精度时首项系数 1、正密度的指数阈值也都有初等例子。该例的参数随 $N$ 变，站点完全同步，不能代替固定参数的 M2 定理。

**通用上界的直接推广。** 任一来自平稳过程的可逆三帧律可用双向整部录像和保测移位拟合。每步独立以 $p,q$ 正反移位，则三帧 TV 至多 $2pq$，相邻两帧保持原律，隐转移数据处理给 $D_h\le(p-q)\log(p/q)$。该结论与四环下界合起来给出所有此类可逆目标的最坏情形精确值 $\Phi(1-2\epsilon)$，$0<\epsilon<1/2$。这段是本次比较的推论。在 M2 里使用真实场与原传感器、不保存选择标签，是比整部录像更具体的实现。

[Wolfer 与 Watanabe，Information Geometry 4 (2021)，定理 7](https://d-nb.info/1251120644/34) 的加法可逆化中点 $(P+P^*)/2$ 是已发表背景，未给本处三帧 TV 插值。[Riechers 等，Phys. Rev. Research 2, 033524 (2020)，式 (28)–(29)](https://csc.ucdavis.edu/~cmg/papers/tsp.pdf) 在时间对称控制的逻辑计算中也有误差对数及非互易概率系数，长于二循环可给系数 1。它的误差约束落在给定逻辑映射上，不能当作此处可逆观测的隐解释定理。

## PC-90064 与相邻预印本

[原题](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009)及[OpenRSI 汇总](https://openrsi.foundation/openrsi-physics/commons/p/PC-090064/)使用有限不可约、互逆支撑的连续时间跳链、确定性标签、已知精确可实现的有限字母目标，收费 $\Delta S$。目标为按窗口长度取上确界、每个固定窗口先令 TV 容差趋零的量及其正性。这个极限顺序没有 $N$ 与容差的联合尺度。以下是公开解题材料和评议，不作期刊同行评审看待。

- [Chen 等存档证明，定理 1](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md) 给 $8\delta_*^2/m_*$，用依赖秩和活跃字母数的有限窗口到平衡模型的距离。[Qian，#1431](https://github.com/OpenRSI-Foundation/physics-commons/issues/1431) 的有界词检验给 $\Delta S\ge2(z-2e)^2/m$，$e<z/2$。
- [#1140 评议，Independent quantitative check on §4](https://github.com/OpenRSI-Foundation/physics-commons/issues/1140) 的中间式已给 $\Delta S/2\ge\Phi([c-2e]_+)$，其中两端符号相关 $-c$、窗口 TV 至多 $e$。原文最后取 $e\downarrow0$。同形函数出现于半步路径费用的下界，不能当作每整步采样 KL 的等号结果。
- [Gladden，Hexagon 2612.03983v1，定理 1](https://hexagonmath.org/pdf/2612.03983v1) 涉及长时间连续记录的 $1/\epsilon$ 量级。[Wang，2612.08559v1，定理 1](https://hexagonmath.org/pdf/2612.08559v1) 给有限连续时间精确与逼近成本的严格差距。均不建立这里的三帧离散精度式。
- **检索缺口**。PC 资料及 [Duman，2612.13543v1，§1.3 和文献 10](https://hexagonmath.org/pdf/2612.13543v1) 提及 Wenjun Zhang 的 [Minimum Dissipation from Three Binary Snapshots](https://zenodo.org/records/24775780/files/Wenjun_Zhang_Manuscript.pdf)。本轮未取到其正文，也未取到 Zenodo 25275109、25439141、25581222 正文。不能据二手索引断言它们的定理范围，尤其不能据此排除 Zhang 的竞争。以上结论限定在可核到的公开资料内。

## Schubr 的连续时间结果与时钟推论

Scott Schubr，[LO-2026-0833 v1](https://research.luminaryoddities.org/LO-2026-0833/v/1)，[正文 §7–8](https://research.luminaryoddities.org/LO-2026-0833/v/1/files/Schubr-Finite-Observations-of-Markov-Jump-Chains.pdf#page=13)，2026-12-29 研究预印本，[Zenodo 25760445](https://doi.org/10.5281/zenodo.25760445)。未核到期刊评审。设两个二值读数同号概率为 $\zeta$，$L=\log(1/\zeta)$，滞后 $T=2\tau$。定理 7.1、式 (7.1)–(7.4) 对均衡的二值表、有限平稳互逆支撑跳链有以下结果。

- 若分类器读两段半窗的整条路径，最小 $\tau S=4L-2\log L+O(1)$。同一定理里的 $L+O(1)$ 是期望跳数。
- 若只读瞬时端点，则最小 $\tau S=\Theta(\zeta^{-2})$。其高速偏置环、均匀相位、泊松净位移与 PRECISION 第四节属同种机制。文中引理 3.1 另有有限着色的泊松回放。
- 定理 8.1 与式 (8.1) 对任意二值状态函数 $f$ 的下界只用一个滞后的同号概率，未要求两色均衡。若 $0<\zeta\le1/100$，则 $T\mathcal J\ge(128\zeta)^{-2}$，$2\mathcal J\le S$。

**对 CLOCK 第四节的推论。** 在其强连续 $L^2(\pi)$、标准 Borel 条件下，若二值标记 $f$ 的同号概率 $\zeta<1/100$，则同样有 $hS\ge 2/(128\zeta)^2$，因此该节 $1/\zeta$ 的阶并不新。以下极限步骤由本次比较补上。

假设 $S<\infty$，取包含 $f$ 的递增有限分割生成整个可测结构，令 $E_j$ 为相应条件期望。在正质量分块上取有限核 $K_j=E_jP_{1/\lambda}E_j$。由投影和骨架不等式，$D(\pi_jK_j\Vert(\pi_jK_j)^\top)\le S/\lambda$，故发生器 $\lambda(K_j-I)$ 的跳链完整路径率至多 $S$。若要保证不可约，可加独立稳态刷新 $\gamma(\Pi_j-I)$，由对数和不等式成本不增。先令 $\gamma\downarrow0$。固定 $\lambda$，由 $E_j\to I$ 强收敛、有界算子指数级数，$e^{\lambda h(K_j-I)}f\to e^{\lambda h(P_{1/\lambda}-I)}f$。再令 $\lambda\to\infty$，泊松随机步数集中和强连续性给 $P_hf$。同号概率随之收敛，用定理 8.1 取极限即可。$\zeta=0$ 排除有限 $S$。亦可参照 [Duman，Hexagon 2612.13543v1，定理 1 与 §2.2](https://hexagonmath.org/pdf/2612.13543v1) 的有限跳链逼近结果。只有额外可靠的二值标记能直接使用以上推论，不能由它断言 M2 三帧全体候选的 $hS$ 最优阶，更不能替换 $D_h$。

## 条件次高斯和任意固定比例全场 TV

[Yan Wang，Phys. Rev. E 102, 052105 (2020)，式 (14)、(20)](https://arxiv.org/pdf/2003.12953)，[DOI](https://doi.org/10.1103/PhysRevE.102.052105)。[Dechant、Sasa，PNAS 117 (2020)，式 (3)](https://arxiv.org/pdf/1804.08250)。两者均为已发表的熵变分与涨落响应背景。Wang 的单侧次高斯界给出均值偏移至多 $\sqrt{2K D(P_0\Vert P_1)}$，只要求参照分布满足相应中心化矩母函数界。

给定中间隐态及中间实测读数，对过去与未来条件律用此式，取单位向量平行于条件均值差 $w-v$，可得 $\|w-v\|^2\le2K D$。由条件独立和 $-4 w\cdot v\le\|w-v\|^2$，LOCAL 第一节的 $D_h\ge2N[EF]_+/K$ 直接成立。不能由这一均值式自动得到第五节对每个 $\epsilon<1$ 的结论，因为少数污染样本可抵消均值。

第五节可独立用事件检验复核。设 $X=-U^-\cdot m^+$，过去换为未来的参照律为 $Q'$。在 $Q'$ 下 $Ee^{2X/K}\le1$，事件 $X\ge N(\delta-\eta)$ 的概率至多 $\exp[-2N(\delta-\eta)/K]$。在候选律下，用真律 $\operatorname{Var} F\le V/N$、全场 TV 和未来的条件方差界，两次 Chebyshev 得该事件概率至少 $1-\epsilon-4(V+KB^2)/(N\eta^2)$。二项 KL 数据处理给

$$
D_h\ge\frac{2N(\delta-\eta)}K
\left(1-\epsilon-\frac{4(V+KB^2)}{N\eta^2}\right)-\log2.
$$

取 $\eta=N^{-1/3}$ 同样得 $\liminf D_h/N\ge 2(1-\epsilon)\delta/K$。此为独立推导，原稿正部截断的余项更好。该式依赖全场 TV 和给定随机中心读数后的条件界，不能替换为单站 TV 或稳态方差。未核到相同结构的已有定理。现有熵变分技术足以快速推出此步，方法优先权应谨慎表述。
