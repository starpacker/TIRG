# 固定轴三帧命题的优先权核查

核查对象为 `TIRG/research_2027/fixed_axis/THREE_FRAMES_ZH.md`。公开检索和引文追溯覆盖能读到的 2026 年 12 月 31 日预印本。这里的“原稿”均指[版本 cafa3bd](../fixed_axis/THREE_FRAMES_ZH.md)。下述“预印本”表示所核版本未核到期刊同行评审，不能等同于已经过评审的定理。[Hexagon 入库说明](https://hexagonmath.org/about)明确，收录不评价正确性、质量或新颖性。本文把可读原文、二手线索、核查时的推导分开。

## 最重要的结论

1. **被审的三帧原稿未充分对照两篇相近文本。** Rodgers 已有一般标准 Borel Markov 源的双滞后、带中心权重的三时残差及最优条件协方差公式，并给了投影后完全可逆的驱动转子。Eve / Nowicki 的研究稿已有一般有界反射泛函、全偶隐模型、单步相对熵下界以及旋转 OU 的三时矩例。证明存在正负反射裕量以后，单站普适正下界是直接推论，且已有的标量下界比稿中 Hoeffding 数值更强。
2. **Petkov 定理 4.1 的重叠程度超过稿末所写。** 取指数形式的余正矩阵即可推出式 (1)，并有更强非线性界。原定理限有限态连续时间链和完整率，离散间隔、标准 Borel 和随机读出的版本只需复用其证明的有限分类部分。下文给出精确归约。这并不意味着 Petkov 已证明本模型的体积下界。
3. 未在已核文本中找到同一套量词，即相互作用四次旋转格场、任意固定非零驱动和任意有限独立高斯读出噪声、所有充分小且与体积无关的帧距、一次三帧全场联合律、任意兼容全偶 Markov 实现的每步 KL 至少为体积的正倍数。最有希望的贡献是**第二节如何制造一致负条件协方差**及**第三节如何为这个真场验证体积一致的集中估计**。不宜将一般反射判据、可逆记录强迫耗散、三帧残差、全偶标准 Borel 宽度、独立副本的线性累加或熵变分式单列为新颖性。未检出同题先例不足以认证首创。

## 直接重合的定理

### 1. Jeremy Rodgers，2026 年预印本

[Minimum Dissipation from Scalar Gaussian Spectra and Finite-Lag Bounds for Incomplete Observations 全文](https://www.academia.edu/173608272/Minimum_Dissipation_from_Scalar_Gaussian_Spectra_and_Finite_Lag_Bounds_for_Incomplete_Observations)，[Zenodo DOI](https://doi.org/10.5281/zenodo.22434924)。核了公开全文。DOI 另经 [Goel 参考文献 14](https://hexagonmath.org/pdf/2612.01799v1) 及 [Schubr 参考文献 12](https://research.luminaryoddities.org/LO-2026-0833/v/1/read) 交叉确认。Zenodo 原站未能逐字比对。未见期刊刊载证明。

- §4，Theorems 4.1、4.2，式 (4.2)–(4.9)，第 8–11 页。一般双边平稳定常标准 Borel Markov 源、普通反演、瞬时有界且中心化的标量读出，宽度为 $d$。令 $\Delta=[-E\{w(Y_0)(Y_{-t}-g(Y_0))(Y_t-g(Y_0))\}]_+$，$0\le w\le1$，$g$ 平方可积。其证明给出端点对本身的 $D(J\Vert J^R)\ge 2r\operatorname{artanh}r\ge8\Delta/d^2$，其中 $r=2\sqrt\Delta/d$。定理写作路径量，证明在过渡到路径之前已得端点量。连续路径结构可删去，只取采样链一步。对反演对称观测优化得 $E[(-\operatorname{Cov}(Y_{-t},Y_t\mid Y_0))_+]$。特例 $g(y)=C(t)y/C(0), w=1$ 恰给稿第四节及数值诊断的 $[C(t)^2/C(0)-C(2t)]_+$。
- §5.1 式 (5.2)，均匀圆上有漂移 Brownian 转子取 $\cos\theta$，整体观测反演同律而残差为 $e^{-2D_\theta t}\sin^2(\omega_0t)/2$，任意非零漂移在充分短正滞后即严格正。§5.3 式 (5.10) 给出线性判据失效、条件判据仍有效的非线性读出。§6.1–6.2 已区分奇变量反演和有记忆探测器。
- 与稿第二节完全匹配的读出处理如下。在存在余量后可将截断半幅 $K$ 取得比 $|s_R-k_R|+1$ 更大。令 $f(v)=\operatorname{clip}(v-k_R)$，截断在 $[-K,K]$。中心窗在 $f$ 的非饱和区，故 $w(f(s))=\chi^2(s-s_R)/\|\chi\|_\infty^2$ 是单值可测权重。把 $f$ 减去其均值 $\bar f$ 后令 $g=-\bar f$。所得残差正是稿中 $W$ 除以窗的常数。无记忆随机读出 $K_s(dy)$ 可在采样链上扩为 $(s,y)$，转移 $P_h(s,dt)K_t(dv)$，稳态边律及其转置都增加同一个给定 $(s,t)$ 的条件因子 $K_s(dy)K_t(dv)$，KL 完全不变。由此单站耗散推论已包含在已有判据中。Rodgers 未提供四次耦合场的负号证明。

### 2. Ŋaélūi ∿ Ihyora，研究版 5.0，2026-10-29

[原文 PDF](https://maciejnowicki-hyperintelligence-eve.com/paper/23844222-naelui-ihyora-reflection-positivity-without-a-stationary-symmetric-markov-extension/paper.pdf) 题为 *A Continuous-Time Obstruction to Symmetric Markov Extension*。[作者档案](https://maciejnowicki-hyperintelligence-eve.com/paper/23844222-naelui-ihyora-reflection-positivity-without-a-stationary-symmetric-markov-extension/) 给出 [Zenodo DOI](https://doi.org/10.5281/zenodo.23844222)，亦见 Schubr 参考文献 2。该研究稿的署名涉及 AI，PDF 题页署名 Artificial Hyperintelligence Eve，存档署名另列 Maciej Nowicki。未见期刊同行评审，应按未评审的公开文本处理并独立检查证明。

- §5，式 (7)–(13)，Theorem 5 允许一般平稳全偶 Markov 源和任意有界镜像半记录特征，明确含离散链。记 $Z_\pm=A(Y_0,Y_{\pm h})$，$r=[-E Z_-Z_+]_+/\|A\|_\infty^2$，$\mathcal J(r)=2\sqrt r\operatorname{artanh}\sqrt r$。一步版即 $h\sigma_h\ge\mathcal J(r)\ge2r$。上面的读出扩张精确保留共用的中心测量噪声。这覆盖非分离的 $A$。信息论核心可由 [Sason，IEEE Trans. Inf. Theory 61, 701–707 (2015)，Prop. 4 式 (19)](https://arxiv.org/pdf/1403.7164) 与条件独立、Jensen 直接得到，Sason 的 Jeffreys 采用两向 KL 的平均。稿中 $\delta^2/(2M^2)$ 在 $M=\|A\|_\infty^2$ 时弱于 $2\delta/M$。
- §6 Theorem 6 为一般余正分类界，归一化与 Petkov 不同。§7 Theorem 11 用路径亲和度给有限互反跳链和满足其假设的扩散一个 $-2\log(1-r)$ 的**完整路径**界。§9 Theorem 15 构造整段反演同律的四状态例。§10 Corollary 17 在 $t_i\in\{0,h\}$ 正好是两滞后 Hankel 检验，§12 式 (42)–(44) 为可逆的旋转 OU 单轴符号观测，三个矩迫使所有兼容全偶解释支付正耗散。§13 Theorem 18 式 (46) 是按负谱模求和的高斯界，要求隐状态联合高斯及线性读出，不能用于任意非高斯竞争者。

### 3. Samuil Petkov，Hexagon 2611.00658v1，预印本

[版本页](https://hexagonmath.org/2611.00658v1) 记录 2026-11-19。PDF 题页写 9 月 5 日，参考文献已含 10 月稿，应以可核公开版本日期为准。[原文](https://hexagonmath.org/pdf/2611.00658v1) §2、§4，Theorem 4.1，式 (8)–(16)。有限不可约双向支持的平稳连续时间跳链，固定瞬时标签，半窗可用同一有限分类规则。下界写的是全路径熵率，非原文直接声明任意标准 Borel 采样链结果。Corollary 3.4 的标准 Borel 结论是排除一个特定对称扩张，不能与定理 4.1 的量词混用。

**核查推导，非 Petkov 原文逐字命题。** 令 $a^\pm=(A(Y_{i,0},Y_{i,\pm h}))_{i=1}^N$，则 $S=-a^-\cdot a^+$。先把向量量化为有限个代表 $a_j$。对 $t\ge0$ 取
$$B_{jk}=\exp(t a_j\cdot a_k)-1.$$
它对称且逐项不小于 $-1$。对任意 $x\ge0$，$x^TBx\ge t\|\sum_jx_ja_j\|^2\ge0$，恰好是余正见证。令 $M_t=E_P e^{-tS}$。Petkov 式 (12) 的违背量就是 $[1-M_t]_+$。对 $0\le r<1$ 有
$$\mathcal J(r)=\sum_{k\ge1}\frac{2r^k}{2k-1}\ge\sum_{k\ge1}\frac{r^k}{k}=-\log(1-r).$$
故其原假设中 $h\sigma_{\rm path}\ge\mathcal J([1-M_t]_+)\ge-\log M_t$。这说明以指数矩建立下界的思路已经蕴含在该文的余正定理中。

**采样链的推广只差条件核。** 条件于中心隐状态和中心读出，记过去和未来量化向量的概率为 $p,q$，亲和度 $H=\sum_j\sqrt{p_jq_j}$。两向数据处理给 $E\{D(p\Vert q)+D(q\Vert p)\}\le2h\sigma_h$。由对称性、算术几何均值和上面余正性，$M_t\ge E\sum_{jk}(1+B_{jk})\sqrt{p_jq_jp_kq_k}\ge E H^2$。Petkov 式 (15) 及凸性随即给
$$h\sigma_h\ge\mathcal J(1-EH^2)\ge\mathcal J([1-M_t]_+)\ge-\log M_t.$$
对固定 $N,t$ 用有界向量一致量化取极限即得稿式 (1)，此处无需空间独立。再代入稿第三节的集中式得 $M_t\le\exp[-t N\delta+t^2NC_T^2/4]$，取 $t=2\delta/C_T^2$ 就有式 (6)。这最后一步是直接推论。证明正裕量与该特殊场的体积一致集中界仍是实质工作。独立站点时 $M_t$ 自行因子化，故独立复制的广延性更不能单列为突破。

**可选加强，仅适用于完整连续时间率。** 以下是核查中的推导。设 $\sigma=\sup_{u>0}D(\pi P_u\Vert(\pi P_u)^T)/u<\infty$。取 $n$ 偶，$u=h/n$，构造几何均值核 $R(x,dy)=\sqrt{P_u(x,dy)P_u^*(x,dy)}$，按共同支配测度定义。$R$ 为 $L^2(\pi)$ 自伴次 Markov 压缩。两端点亲和度 $A_h$ 不小于网格路径亲和度 $\langle1,R^n1\rangle\ge\langle1,R1\rangle^n$，后一步用偶次幂的谱 Jensen。不等式 $(a-b)\log(a/b)\ge4(\sqrt a-\sqrt b)^2$ 和转置对称性给 $\langle1,R1\rangle\ge1-u\sigma/4$。令 $n\to\infty$ 得 $A_h\ge e^{-h\sigma/4}$。上段 $M_t\ge EH^2\ge (EH)^2\ge A_h^2$，故完整率满足 $h\sigma\ge -2\log M_t$。因子 2 不应移到单个 $h\sigma_h$ 上。有限链相近论证见 Eve / Nowicki §7 和 Schubr Lemma 7.3。

## 其余核实的同行评审文献和预印本

- [Jorgensen、Neeb、Ólafsson，SIGMA 12 (2016) 058，Lemma 2.3(i)](https://sigma-journal.com/2016/058/sigma16-058.pdf)，已刊。Markov 投影条件推出反射正性，定性基础。
- [Skinner、Dunkel，PNAS 118 (2021) e2024300118](https://doi.org/10.1073/pnas.2024300118)，[核对作者全文 Fig. 2E 及附录 (A27)–(A29)](https://arxiv.org/pdf/2011.08765)，已刊。两个反偏置模式的切换随机游走有整段可逆的粗记录，却可由连续两次跃迁的统计给正下界。按跳变计数的两个相继跃迁与三个固定日历时刻不同。
- [Aguilera、Ito、Kolchinsky，PRL 136 (2026) 077101](https://doi.org/10.1103/xgkj-dxzh)，[核对全文式 (2)–(3)](https://arxiv.org/pdf/2505.10444)，已刊。多体相对熵矩约束的双对偶式已有。若直接代入真实可见正反律，二者同律时该值为零。稿中比较的是替换过去核后的辅助律与真律，非直接套入可见反演。类似地，[Raux、Maier、Seifert，PRE 114 (2026) 054139](https://doi.org/10.1103/h28h-g7g7)，[核对式 (30)](https://arxiv.org/pdf/2608.03619)，已刊，分子为两时相关不对称性，不能给本观测的正下界。
- [Anonymous，Zenodo 23118474，2026-10-03，未评审](https://evidencepress.org/releases/hidden-dissipation-floor/)，[核对原文源码 Corollary 7](https://github.com/ipitchford/hidden-dissipation-floor/blob/main/PAPER.tex)。有限态确定标签下，两个半窗的无跳变生存事件负相关给下界，不要求 renewal，但这两个事件需窗内轨迹。类似地 [Dobrynin、Stroujkova，arXiv:2611.24898v1](https://arxiv.org/pdf/2611.24898)，式 (5)、(7)、补充材料 S5，二值传感器、有限态兼容源，通过生存曲率与固定时间生存概率建界。Fig. 2a 另有两滞后相关符号。
- [Aznagulov，arXiv:2609.14623v2，2026-11-20](https://arxiv.org/pdf/2609.14623)，Lemma D.0 式 (D.2) 控制有限发生器路径到算术可逆化的正向 KL，Theorem D 式 (D.3) 控制驻留密度偏离完全单调锥的代价。该 KL 方向与本稿 (1) 相反。v1 的零下确界猜想已在 v2 撤回。
- [Schubr，LO-2026-0833，预印本](https://research.luminaryoddities.org/LO-2026-0833/v/1/read)，Thm. 7.1、Lemma 7.3，有限互反链。镜像两端二值极端不一致与完整半窗分类的最小代价阶不同。Lemma 7.3 已有可逆比较路径到真路径的反向 KL，$D(B\Vert P)\le\tau\sigma/4$。在此有限连续链范围，将这条界用在 $2h$ 窗上，反射正性和熵变分同样直接给 $h\sigma\ge-2\log M_t$。其参考文献 2、8、12 分别交叉引用 Eve / Nowicki、Petkov、Rodgers。
- [Duman，Hexagon 2612.13543v1，2026-12-31](https://hexagonmath.org/pdf/2612.13543v1)，§1.1 式 (1.1)、Theorems 1–2。明确使用标准 Borel 全偶隐过程及 $\sup_t\sigma_t$，在随机连续记录下研究全部时间表上至多 $m$ 个读数或视窗的联合律，有限证书与最小值的存在性。不是一组固定等间距三帧。逐时独立测量噪声会破坏记录随机连续性。该文还构造任意指定个数的短窗都与平衡完全一致的例子。故三帧充分是所考察场的性质。
- [Goel，Hexagon 2612.01799v1](https://hexagonmath.org/pdf/2612.01799v1)，Theorem 3 在附加正则性下扩到一般 Borel 源，Theorem 4 区分奇变量。主要是谱峰和时间窗积分约束。[Gladden，Hexagon 2612.03983v1](https://hexagonmath.org/pdf/2612.03983v1) Thm. 1 与 [Wang，Hexagon 2612.08559v1](https://hexagonmath.org/pdf/2612.08559v1) Thm. 1 分别处理二值可逆记录的逼近代价和精确、近似实现之间的严格间隙。二者均为有限连续时间竞争者。
- 关于不能直接核实的 Zenodo 线索，[Duman §1.3 及参考文献 10、11、24](https://hexagonmath.org/pdf/2612.13543v1) 列 W. Zhang 的 *Minimum dissipation from three binary snapshots*（[24775780](https://zenodo.org/records/24775780)），X. Cao、W. Xiao 的 *How many observations does it take to detect hidden dissipation?*（[25275109](https://zenodo.org/records/25275109)），S. Douglas、N. Mghirbi 的 *Snapshot asymmetry and the least rate of hidden irreversibility*（[25605072](https://zenodo.org/records/25605072)）。站点、DOI、元数据及题名追索未得可读原稿，故仅作待检索线索，不据其裁定具体优先权。
