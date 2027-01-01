# 奇耗散与负谱界的查新，以及固定遍历模型上的尖锐性

## 查新对象与结论

设 $P_t$ 是 Hilbert 空间上的强连续收缩半群，$L$ 为其生成元，$J=J^*=J^{-1}$，$\Pi_-=(I-J)/2$。问题是在

$$
 P_t^*=JP_tJ,\qquad -\operatorname{Re}\langle f,Lf\rangle\ge \gamma\|\Pi_- f\|^2
$$

下，能否不引入偶子空间的谱隙、空间 Poincaré 常数、频率上限或有限维假设，统一控制

$$
 \kappa(t)=\| (JP_t)_-\|=\max(0,-\inf\sigma(JP_t))\le C(1+x)e^{-x},\qquad x=\gamma t/2.
$$

这里的负部取非负绝对值。查阅下列原文后，未找到同时具有这些量词且直接给出这一结论的定理。已有文献覆盖了非实谱的半速界、特定共振模型的全范数界，以及本项目下界所需的圆周电报过程。最值得主张的新点是**只控制奇方向耗散，仍可对全空间的反射半群给出单侧、逐时刻、量级尖锐的界**。尚不能据此断言首次发现。检索覆盖 Web 和 arXiv 的 Krein space、J-self-adjoint block operator、damped wave semigroup、hypocoercivity with involution、persistent random walk、negative autocorrelation、momentum reversal 等组合，可能遗漏其他术语或非索引论文。

## 三类最接近的结果

1. **生成元的谱位置。** Giribet、Langer、Martínez Pería、Philippe、Trunk，[J. Funct. Anal.，DOI 10.1016/j.jfa.2019.108455](https://doi.org/10.1016/j.jfa.2019.108455)，[预印本 §3，命题 3.1，式 (3.3)、(3.7)](https://arxiv.org/pdf/1903.01519#page=6)。有界块矩阵对角块自伴、非对角块互为负伴随时，非实谱实部至多为两对角块谱上端的平均。代入本问题，上端分别为 $0$ 或更小与 $-\gamma$ 或更小。无界情形可对照 Langer 和 Strauss [J. Spectr. Theory，DOI 10.4171/JST/158](https://doi.org/10.4171/JST/158)，[定理 4.13 及其定义域假设](https://arxiv.org/pdf/1410.1213)。另见 Jacob、Trunk、Winklmeier，[J. Evol. Equ. 8 (2008)，命题 3.1](https://arxiv.org/pdf/math/0703247)，[DOI 10.1007/s00028-007-0351-6](https://doi.org/10.1007/s00028-007-0351-6)，在位移正、速度负的 Krein 空间中处理阻尼振动生成元。它们对理解结构很有用，但生成元的谱位置不足以直接作出所需的反射二次型估计。

2. **阻尼波与圆周电报过程。** Dell’Oro、Liverani、Pata，[arXiv:2304.05816，定义 4.1、定理 4.2、命题 4.5](https://arxiv.org/pdf/2304.05816#page=6)，处理 $u''+2f(A)u'+Au=0$，以同一正自伴算子作函数演算。最慢谱点共振时，得到全半群范数 $C(1+t)e^{-m_*t}$。若 $f=\alpha=\gamma/2$、$\inf\sigma(A)=\alpha^2$，这直接蕴含我们的一个特例。若存在 $0<s<\alpha^2$ 的谱点，全范数速率至多 $\alpha-\sqrt{\alpha^2-s}$，可任意慢。Miclo 和 Monmarché，[arXiv:1209.3588](https://arxiv.org/abs/1209.3588)，[作者版引理 1、3、4、6](https://www.ljll.fr/~monmarche/documents/Articles/13_MM.pdf)，已分解圆周恒速翻转过程并算出各模态的半群范数。应明确引用该模型与计算，区分随后抽取反射符号和优化频率的步骤。

3. **带反演的亚强制性。** Bernard、Fathi、Levitt、Stoltz，[DOI 10.5802/ahl.129](https://doi.org/10.5802/ahl.129)，[假设 2–4、定理 1](https://arxiv.org/pdf/2003.00726#page=8)，采用 $RLR=L^*$ 等结构，附加宏观强制性和有界性条件，给出生成元逆算子范数界。其微观子空间与这里的奇子空间不可混同。Gao、Liu、Liu，[DOI 10.1007/s10440-024-00702-w](https://doi.org/10.1007/s10440-024-00702-w)，[定理 2.2](https://arxiv.org/pdf/2408.13600#page=5)，讨论欠阻尼平衡下的动量反演。Cao、Lu、Wang，[DOI 10.1007/s00205-023-01922-4](https://doi.org/10.1007/s00205-023-01922-4)，[假设 1–3、定理 1](https://arxiv.org/pdf/1908.04746#page=3)，用空间 Poincaré 等条件估计中心化全范数收敛。这些目标均不同于单一滞后处的负部。相关时间积分界的另一例见 Dechant、Garnier-Brun、Sasa，[Phys. Rev. Lett. 131, 167101 (2023)](https://doi.org/10.1103/PhysRevLett.131.167101)，[作者稿](https://arxiv.org/pdf/2303.13038)。

## 为什么不能只引用谱界或共振

以下为本次复核的推导。令 $\alpha=\gamma/2$。在复化空间若 $Lf=\lambda f$，由 $JL$ 自伴可知非实特征值对应 $\langle f,Jf\rangle=0$，继而 $\operatorname{Re}\lambda\le-\alpha$。实特征值则满足 $\langle f,Jf\rangle\ge(1+\lambda/\alpha)\|f\|^2$。慢实模态逐个为正，仍须控制不同模态的叠加、近简并和无完备特征基的情形。

例如 $J=\operatorname{diag}(1,-1)$，$L=-\alpha I+\left(\begin{smallmatrix}\alpha&\omega\\-\omega&-\alpha\end{smallmatrix}\right)$。临界点 $\omega=\alpha$ 给出 $\|P_t\|=(\sqrt{1+x^2}+x)e^{-x}$，而 $\kappa(t)=(\sqrt{1+x^2}-x)e^{-x}$。两者相差约 $4x^2$ 倍。做下界时若只指向临界 Jordan 块，会恰好取错符号。

当 $\omega>\alpha$，令 $y=t\sqrt{\omega^2-\alpha^2}$，$d=x\sin(y)/y$，则 $\kappa(t)=(\sqrt{1+d^2}-d)e^{-x}$。对 $0<\omega<\alpha$ 换成 $\sinh(z)/z$，其中 $z=t\sqrt{\alpha^2-\omega^2}$，故 $d>0$。在这种恒摩擦标量块及其正交直和/直积分中，令 $\rho=-\inf_{y\ge0}\sin(y)/y\approx0.21723$，就得到最优统一包络 $(\sqrt{1+\rho^2 x^2}+\rho x)e^{-x}$。这是由已知二阶振子的直接运算得到，仅供比较。推广到一般非对易生成元是实质性的另一步。

## 附加推论：一个固定、指数混合的平衡体系，甚至只读取偶二值信号

以下构造也是本次推导。它可排除一种潜在质疑，即线性前因子是否只能来自制备时冻结的随机频率，或来自读取奇变量。取可数稠密频率 $\omega_n\in[\alpha,2\alpha]$，在可数乘积空间上取独立振子

$$
 dQ_n=\omega_n V_n\,dt,\qquad
 dV_n=(-\omega_n Q_n-2\alpha V_n)\,dt+\sqrt{4\alpha}\,dW_n .
$$

平稳分布为独立标准高斯，$J$ 同时翻转全部速度。有限柱函数上的高斯分部积分给出 $L^*=JLJ$ 对应的半群反演和

$$
 -\langle f,Lf\rangle=2\alpha\sum_n\|\partial_{v_n}f\|_2^2
 \ \ge\ 2\alpha\,\mathbb E\operatorname{Var}(f\mid Q)
 \ \ge\ \gamma\|\Pi_-f\|_2^2.
$$

有限维半群及其伴随都保持前 $N$ 个振子的总次数至多 $N$ 的多项式空间。相应正交投影与半群交换且强收敛到恒等，可在生成元图范数逼近。强连续性由收缩和柱函数稠密性得到。故该构造满足抽象假设。

在每个有限乘积中，中心化 $L^2$ 范数等于归一化线性漂移矩阵指数的算子范数。见 Arnold、Schmeiser、Signorello，[定理 2.3、式 (2.4)](https://arxiv.org/pdf/2003.01405#page=4)，[DOI 10.4310/CMS.2022.v20.n4.a5](https://doi.org/10.4310/CMS.2022.v20.n4.a5)，在不变高斯归一化后取对偶即可。每个漂移块的指数为

$$
 e^{-x}\left(\cos y\,I+t\,\frac{\sin y}{y}
 \begin{pmatrix}\alpha&\omega_n\\-\omega_n&-\alpha\end{pmatrix}\right),
 \qquad y=t\sqrt{\omega_n^2-\alpha^2}.
$$

连续延拓至 $y=0$，范数统一不超过 $(1+3x)e^{-x}$。由稠密性传至可数乘积，故体系在中心化 $L^2$ 上指数混合，特别是遍历。

取 $F_n=\operatorname{sgn}Q_n$，它是均值为零、范数为一的偶二值读出。令 $C_n(t)=\mathbb E F_n(0)F_n(t)$，则

$$
 C_n(t)=\frac2\pi\arcsin\!\left[e^{-x}\left(\cos y+x\frac{\sin y}{y}\right)\right].
$$

这是因为相关系数为 $r$ 的一对标准高斯可视为同一二维各向同性高斯在夹角 $\arccos r$ 的两个方向的投影，异号概率为 $\arccos(r)/\pi$。由频率稠密性，$x\ge3\pi/(2\sqrt3)$ 时可任意逼近 $y=3\pi/2$，从而

$$
 \kappa(t)\ \ge\ \sup_n[-C_n(t)]\ \ge\ \frac4{3\pi^2}x e^{-x}.
$$

这里系统固定，允许按滞后选择坐标。若要求**同一个二值读出**，还可排除任何次幂 $\beta<1$ 的统一前因子。预先在该频率表中加入独立子列

$$
 x_m=2^{2^{m+1}},\quad w_m=15\cdot16^{-m},\quad
 \omega_m'=\alpha\sqrt{1+(3\pi/(2x_m))^2},\qquad m=1,2,\ldots
$$

令 $Z=\sum_m\sqrt{w_m}Q'_m$，因 $\sum w_m=1$，这是标准高斯。固定 $F=\operatorname{sgn}Z$。在 $t_m=x_m/\alpha$ 处，$e^{x_m}\mathbb E[Z(0)Z(t_m)]$ 的第 $m$ 项为 $-2w_m x_m/(3\pi)$。前面各项合计绝对值至多 $1+2x_{m-1}/(3\pi)=o(w_m x_m)$，后面各项至多 $(1+x_m)w_m/15$。因此对充分大 $m$，再次用高斯异号公式有

$$
 -\mathbb E[F(0)F(t_m)]\ge \frac{w_m}{5\pi}x_m e^{-x_m},
 \qquad w_m=\frac{240}{(\log_2 x_m)^4}.
$$

于是任何 $\beta<1$、任何有限 $C$，$C(1+x^\beta)e^{-x}$ 都不能控制这一固定二值信号在所有长时的负相关。此处下界有对数损失且只沿子列成立。模型为无限个独立热平衡振子，不意味着有限实验装置在全部长时达到这一量级，也不产生对任何真实样本的额外统计证据。
