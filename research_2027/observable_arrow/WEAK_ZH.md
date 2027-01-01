# 两帧电影中的两个问题，驱动越弱，手性标定越重要

取[原 M2](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_144_M2_VOLUME_UNIFORM_SELECTION/REPORT.md)的真实相互作用旋转场和 [R165 的手性相机](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_165_M2_HANDEDNESS_CALIBRATION/REPORT.md)。使用**同一对固定时刻、同一硬件、同一空间行**。问两个问题，每次在两个简单假设中二选一。

- **有无耗散**。系统在无驱动的平衡态，还是有指定驱动 $g$ 的非平衡稳态？
- **时间方向**。系统有指定的非零驱动 $g$，给出的电影是正放还是倒放？

每条记录都有一个独立抽取的手性符号，整条内保持不变。设可靠度为 $\eta$，第二通道增益为 $\lambda$，$0\le\eta,\lambda\le1$。用等先验，目标错误率固定在 $(0,1/2)$。记达到目标所需的最少独立双帧记录数为 $n_{\rm diss},n_{\rm dir}$。

**定理。** 对任意正测量噪声方差，存在一个固定 $h_*>0$。预先选择任一 $0<h\le h_*$，不随驱动变小或体积变大调整。对充分小的 $|g|>0$ 有

$$
 \boxed{\quad n_{\rm diss}\asymp\frac1{g^4+\eta^2\lambda^2 g^2},
 \qquad n_{\rm dir}\asymp\frac1{\eta^2\lambda^2g^2}.\quad}             \tag{1}
$$

常数允许依赖所选的 $h$、已知物理参数、噪声和目标错误率，对站点数 $N$、实单位空间行 $w$、$\eta,\lambda,g$ 一致。分母为零表示判别不可能。若驱动符号也未知，有无耗散可用双侧检验，结论不变。判断正反播放须给定驱动符号，否则两方向的复合假设有完全相同的观测律集合。

每站耗散 $s_N\asymp g^2$。于是当 $\eta\lambda\ll |g|$ 时，判断是否耗散仍只要 $O(s_N^{-2})$ 份记录，而方向判别所需记录与它的比值趋于无穷。$\eta=0$ 时甚至任意长度的一条电影都方向盲。若 $\eta\lambda$ 固定非零，两种判别都只要 $\Theta(s_N^{-1})$ 份记录。这里的尺度比较采用固定物理单位，交界处的数值系数依赖相机和帧距。

## 1. 模型及读数

取 $d$ 维周期格点，边长至少三格。记
$$
 H=\tfrac{\kappa}{2}\sum_{\langle ij\rangle}|\phi_i-\phi_j|^2+
   \sum_i\left(\tfrac r2|\phi_i|^2+\tfrac u4|\phi_i|^4\right),\qquad
 d\phi=(-\Gamma I+gJ)\nabla H\,dt+\sqrt{2\Gamma T}\,dW_t.
$$
$J(x,y)=(-y,x)$ 逐站作用。$r,u,\kappa,\Gamma,T>0$ 固定已知。全分量在物理反演下为偶，外驱动固定。平稳律为 $\mu\propto e^{-H/T}$，每站熵产生率 $s_N=k_Ng^2$，其中
$$
 k_N=(\Gamma N)^{-1}E_\mu\operatorname{tr}\nabla^2H
 \in [2r/\Gamma,\,(2(r+2d\kappa)+8uT/r)/\Gamma].
$$
这些由 Gibbs 分部和强凸性得到。以下用任意实单位空间行 $w$，$U=w\cdot\phi_1$、$V=w\cdot\phi_2$。每对电影的两个时刻为 $0,h$，读数为
$$
 Y(t)=(U_t+\xi_{1,t},\, S\lambda V_t+\xi_{2,t}),\quad
 \Pr(S=+1)=(1+\eta)/2 .
$$
噪声独立，$\xi_{a,t}\sim N(0,\sigma_a^2)$，$\sigma_a>0$。$S$ 独立且不交给观察者。不同记录从独立平稳初态开始，使用独立热浴、符号和噪声。本结论计算记录数，不含平稳制备成本。

记已校准时的双帧密度为 $p_{g,\lambda}$。对第二分量的内部反射把 $g$ 换成 $-g$，这也恰好是 Gibbs 伴随。保持增益 $\lambda$，混合密度为
$$
 p_g^\eta=\tfrac{1+\eta}2p_{g,\lambda}+\tfrac{1-\eta}2p_{-g,\lambda},
 \quad (p_g^\eta)^{\rm rev}=p_{-g}^\eta .
$$
在 $g$ 固定时，所有 $\eta$ 共有完全相同的单帧联合律和各单个通道的完整历史律。后一性质对第二通道来自两分量同时变号的旋转对称性。第一通道在任何 $g$ 和任意时长都严格时间可逆。

## 2. 一个固定正帧距就给出双向稳定性

设 $P_t^g=e^{tL_g}$ 是真实半群，$L_g=-D+gA$，其中 $D=-L_0$ 正自伴，$A=J\nabla H\cdot\nabla$。写
$$
 C_g(h)=E[U_0 U_h],\qquad
 F_g(h)=E[U_0 V_h-V_0 U_h],\qquad
 K_w=E_\mu H_{UU}\in[r,K_*],\qquad K_*=r+4d\kappa+4uT/r .
$$
$H_{UU}$ 为沿第一分量空间行 $w$ 的二阶方向导数。

**固定帧距引理。** 先选任意已知 $0<G<\infty$。存在 $h_*>0$，只依赖物理参数及 $G$，使对 $g^2,{g'}^2\in[0,G^2]$ 和 $0<h\le h_*$，
$$
 \begin{split}
 \frac{Tr}{4}h^2
 &\le -\frac{C_g(h)-C_{g'}(h)}{g^2-{g'}^2}\le T K_* h^2
                  \quad(g^2\ne {g'}^2),\\
 T h&\le F_g(h)/g\le 3 T h\quad(g\ne0).
 \end{split}                                                         \tag{2}
$$
这里 $Tr$ 表示 $T$ 乘 $r$。特别地，一个充分短、固定且非零的物理时滞足以唯一识别驱动的平方。噪声独立，观测第一分量的双帧乘积期望正是 $C_g(h)$。

**证明。** 首先给出体积一致的参数导数。Gibbs 分部给反对称型
$$
 \langle f,A v\rangle=T E_\mu (J\nabla f)\cdot\nabla v,\qquad
 |\langle f,A v\rangle|\le\Gamma^{-1}\|D^{1/2}f\|_2\|D^{1/2}v\|_2 .
$$
等式中二阶导数与 $J$ 缩并为零，$\|\cdot\|_2$ 为 $L^2(\mu)$ 范数。固定实 $g$，令 $u_0=P_t^g f$，$u_j(0)=0$ 且
$\dot u_j=L_g u_j+A u_{j-1}$ 对 $j\ge1$ 成立。取内积后用 Young 得
$$
 \|u_j(t)\|_2^2+\int_0^t\|D^{1/2}u_j\|_2^2\,ds
    \le\Gamma^{-2}\int_0^t\|D^{1/2}u_{j-1}\|_2^2\,ds
    \le\Gamma^{-2j}\|f\|_2^2 .
$$
最后用了 $u_0$ 的能量等式。可以在 Gibbs 一阶 Sobolev 空间的稠密有限维子空间求解后取弱极限。上述能量界和型界分别控制空间范数及时间导数的对偶范数，弱方程通过线性极限，零初值的齐次解由能量唯一。该型的半群等于真实扩散半群。具体地，有限盒内真实 Markov 半群是 Gibbs 二范数收缩，在光滑紧支函数上满足后向方程。其弱预解方程的解以截断平方乘解作测试，反对称型的内部项为零，截断梯度与解的交叉项用 Young 吸收，得到全局有限梯度能量，从而由同一弱方程的唯一性识别。这里局部平滑性来自有限维的非退化扩散。

故对 $|\delta|<\Gamma$，级数 $\sum_{j\ge0}\delta^j u_j$ 在上述空间收敛，代回即为 $P_t^{g+\delta} f$。特别地 $\|\partial_g^j P_t^g\|_{2\to2}\le j!\Gamma^{-j}$，没有 $N$ 因子。

再用 [R146 的真实局域多项式估计](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_146_REVERSIBLE_CAMERA_DENSITY_COST/REPORT.md)。对 $j\le3,\ k\le2$，$\partial_g^k L_g^j U,\partial_g^k L_g^j V$ 在 $|g|\le G$ 的二范数一致有界。每个站点的多项式只涉及固定图距离内的变量，次数和系数有界且奇对称。强凸 Gibbs 集中给各站点一致矩，Poincaré 作用于归一加权和，梯度只有有界重叠。生成元多项式公式可用截断和矩界验证。

Gibbs 分部及 $L_g^*=L_{-g}$ 给
$$
 C_g(h)=E U^2-\Gamma T h+
   \tfrac12(\Gamma^2-g^2)TK_w h^2+R_g(h),\qquad
 R_g(h)=\int_0^h\tfrac{(h-s)^2}{2}\langle U,P_s^g L_g^3 U\rangle ds .
$$
这里 $\langle L_{-g}U,L_g U\rangle=(\Gamma^2-g^2)TK_w$ 用了两分量的相同方向力方差。由前述两界 $\sup_g|\partial_g^2 R_g|\le C h^3$，且 $R_g$ 是偶函数。故 $|\partial_g R_g|\le C|g|h^3$，即
$|R_g-R_{g'}|\le C h^3 |g^2-{g'}^2|/2$。同样 $F_g(h)=2gT h+\widetilde R_g(h)$，二阶积分余项为奇函数且 $|\partial_g\widetilde R_g|\le C h^2$。减小 $h_*$ 即得 (2)。这一步避免了把只对固定 $g$ 有效的短时不等式用到 $g\to0$。

## 3. 任意固定正噪声的 Hellinger 上界

令 $\mathcal H^2(p,q)=\int(\sqrt p-\sqrt q)^2$。证明
$$
 \begin{aligned}
 \mathcal H^2(p_g^\eta,p_0^\eta)&\le C(g^4+\eta^2\lambda^2g^2),\\
 \mathcal H^2(p_g^\eta,p_{-g}^\eta)&\le C\eta^2\lambda^2g^2.
 \end{aligned}                                                       \tag{3}
$$
这里只需 $|g|\le \Gamma/2$。证明保留完整相互作用，且四次势没有作幅度截断。

### 3.1 同一初态和热浴上的灵敏度

初态 $\phi(0)\sim\mu$ 不依赖 $g$。记 $b_g=(-\Gamma I+gJ)\nabla H$，$B_g=Db_g$，此处 $D$ 在微分符号中表示对场求导。沿同一初态和 Wiener 驱动定义 $Z=\partial_g\phi,\ W=\partial_g^2\phi$。从零初值起有
$$
 \dot Z=B_g Z+J\nabla H,\qquad
 \dot W=B_g W+2J\nabla^2 H Z+D^2b_g[Z,Z] .                            \tag{4}
$$
在每个有限盒，这些是通常的加性噪声流导数。给定连续噪声路径，减去该路径后得到常微分方程。大场下，负四次径向漂移压倒由该给定路径产生的低次项，故有限时段内可在每条路径上作局部化和参数求导。

记 $J_{ij}(t,s)$ 为 $\dot z=B_g z$ 的传播矩阵从站 $j$ 到站 $i$ 的 $2\times2$ 块。现场四次 Hessian 在径向基下为 $u|\phi_i|^2\operatorname{diag}(3,1)$，乘 $-\Gamma I+gJ$ 后对称部分的负号矩阵行列式为 $u^2|\phi_i|^4(3\Gamma^2-g^2)$ 且对角非负。现场线性项也耗散，近邻非对角块范数至多 $\kappa\sqrt{\Gamma^2+g^2}$。因此
$$
 \|J_{ij}(t,s)\|\le \exp[C(t-s)-\mathrm{dist}(i,j)] .                \tag{5}
$$
确实，对始于 $j$ 的单位扰动，$e^{\mathrm{dist}(i,j)}|z_i|$ 的最大值上右导数至多该最大值乘 $2d\,e\,\kappa\sqrt{\Gamma^2+g^2}$。图距离下的指数核对周期盒一致可和。

对 $t\le h_*$，(4)–(5)、单点 Gibbs 矩及 Hölder 给每个固定 $p\ge2$ 的 $\sup_i\|Z_i(t)\|_p+\sup_i\|W_i(t)\|_p\le C_p$。先对第一式用 $J\nabla H$ 的逐点矩界作时间卷积，再把所得的任意阶矩代入第二式。为避免任意空间行求和时损失 $\sqrt N$，还需局部化梯度。

令 $\mathscr D_j$ 表示一个初态分量导数，或热浴在给定时刻 $\tau$ 对站 $j$ 的一个 Cameron–Martin 导数核（作用于噪声速度）。初态导数对 $\phi$ 给出 (5)，热浴核为 $\sqrt{2\Gamma T}\,\mathbf1_{\tau\le t}J_{ij}(t,\tau)$ 的相应列。对 $Z,W$ 逐次给出
$$
 \|\mathscr D_j Z_i(t)\|_p+\|\mathscr D_j W_i(t)\|_p
 \le C_p e^{-\mathrm{dist}(i,j)/2}.
$$
详细地，给 (4) 求导，保留左侧共同线性传播。$Z$ 的附加源是 $D^2 b_g[\mathscr D_j\phi,Z]+J\nabla^2 H\,\mathscr D_j\phi$。$W$ 的源有
$D^2 b_g[\mathscr D_j\phi,W]$、
$2J(\nabla^3 H[\mathscr D_j\phi,Z]+\nabla^2 H\,\mathscr D_j Z)$、
$D^3 b_g[\mathscr D_j\phi,Z,Z]+2D^2 b_g[\mathscr D_j Z,Z]$。
每个乘积仅涉及现场与近邻且只含一项被求导量。由 Hölder 和 (5)，第一次卷积可保留距离指数 $3/4$，第二次保留 $1/2$。例如只要 $a'<\min(a,1)$，
$\sum_k e^{-d_{ik}-a d_{kj}}\le e^{-a'd_{ij}}\sum_k e^{-(1-a')d_{ik}}$。
以上导数也给输入空间中的弱梯度。可沿任一有限组 Cameron–Martin 方向作一维高斯分部，先用紧支测试，场及导数矩保证去截断，再用稠密方向和核二范数界识别 Brownian 梯度。

因此 $Q=w\cdot Z_a$ 或 $w\cdot W_a$ 对任一分量 $a$ 均满足 $\|\,|\mathscr D Q|\,\|_p\le C_p$。这来自 $\ell^2$ 卷积不等式作用于 $|w|$，加上热浴导数在 $[0,h_*]$ 上积分。初态 Gibbs 与 Wiener 乘积律的 Poincaré 常数至多 $\max(T/r,1)$。这些 $Q$ 均由全局取负而均值零。对 $Q$ 和 $Q^2$ 分别用 Poincaré，得到
$$
 E Q^2\le C,\quad E Q^4\le (E Q^2)^2+
          C (E Q^4)^{1/2}(E|\mathscr D Q|^4)^{1/2}\le C' .
$$
末式可先移项再解二次不等式。由此得到任意归一空间行的一致四矩控制。

### 3.2 观测平滑与符号混合

给定初态、热浴和 $S$，两帧观测是均值 $m(g,\lambda)$、固定正对角协方差 $\Sigma$ 的四维高斯。$m$ 以及关于 $g,\lambda$ 的一、二阶导数的四矩由上一节及 Gibbs 矩一致控制。对 $a,b\in\{g,\lambda\}$，令
$$
 D_a=(Y-m)^\top\Sigma^{-1}m_a,\qquad
 D_{ab}=D_a D_b+(Y-m)^\top\Sigma^{-1}m_{ab}
                     -m_a^\top\Sigma^{-1}m_b.
$$
则 $p_a/p=E[D_a\mid Y]$，$p_{ab}/p=E[D_{ab}\mid Y]$。路径上求导与期望可交换，因为高斯平移密度的前两阶导数有界，相关因子的四矩在参数邻域内一致有界，配合参数积分即得。条件 Jensen 给 $E_p|p_a/p|^4+E_p|p_{ab}/p|^2\le C$，故对 $p=p_g^\eta$，
$$
 \|\partial_a\sqrt p\|_2+\|\partial_{ab}\sqrt p\|_2\le C .             \tag{6}
$$
这里二范数按 Lebesgue 测度，使用 $\partial_{ab}\sqrt p=\sqrt p[(p_{ab}/p)/2-(p_a/p)(p_b/p)/4]$。沿参数线作积分时可先逐点应用微积分，再用 Minkowski。

在 $g=0$，$\partial_g\sqrt{p_g^\eta}$ 恰等于校准情形的 $\eta$ 倍。又在 $\lambda=0$，校准密度关于 $g$ 为偶函数。由 (6) 的混合导数界，零驱动时的导数范数至多 $C\eta\lambda$。对 $g$ 展开到一阶，余项二范数至多 $C g^2$，得到 (3) 首行。

方向比较还须保留全部 $\eta$ 因子。设 $p=p_{g,\lambda}$、$q=p_{-g,\lambda}$。在 $g=0$ 或 $\lambda=0$ 都有 $\sqrt p-\sqrt q=0$，故由 (6) 对矩形积分得 $\mathcal H(p,q)\le C\lambda|g|$。混合密度之和仍为 $p+q$、差为 $\eta(p-q)$，于是
$$
 \mathcal H^2(p_g^\eta,p_{-g}^\eta)
 \le\eta^2\int\frac{(p-q)^2}{p+q}\le2\eta^2\mathcal H^2(p,q).
$$
这证明 (3) 的第二行。

## 4. KL 和样本成本的两侧界

**同一幂次也用于 KL。** 由于第 3 节有任意固定阶的梯度界，投影四矩的证明可反复作用于 $Q^{2^k}$。例如用 $p=8$ 的梯度界及 $E Q^4\le C$，
$E Q^8\le C+C(E Q^8)^{3/4}$。这已足够把 (6) 中的二范数改为权重 $1+|Y|^2$ 的二范数。具体地，条件 Jensen 后以 Cauchy 分开 $1+|Y|^2$ 及 $D_a^4$ 或 $D_{ab}^2$，分别用 $Y$ 的四矩及灵敏度八矩。特别有 $\int(1+|y|^2)|\partial_{ab}\sqrt p|^2dy\le C$，于是 (3) 的两个界均可用该加权积分。常数可随测量噪声趋零而发散。上述测量密度有统一上界，且由于 $E m=0$，Jensen 给
$$
 p(y)\ge \varphi_\Sigma(y)\exp\big[-E|\,\Sigma^{-1/2}m\,|^2/2\big]
       \ge c\,\varphi_\Sigma(y),
$$
$\varphi_\Sigma$ 为同噪声的中心高斯密度。因此任意两者 $|\log(p(y)/q(y))|\le C(1+|y|^2)$。用 $x\coth(x/4)\le4+|x|$，
$$
 D_{\rm KL}(p\Vert q)
 \le\int (p-q)\log(p/q)
 \le C\int (1+|y|^2)(\sqrt p-\sqrt q)^2\,dy.
$$
这给出任意固定正噪声的 KL 上界。为取得下界，取两个真实统计量
$$
 B=Y_1(0)Y_1(h),\quad W_{\rm obs}=Y_1(0)Y_2(h)-Y_2(0)Y_1(h).
$$
所有参数下它们的二矩一致有界。$B$ 的期望为 $C_g(h)$，$W_{\rm obs}$ 的期望为 $\eta\lambda F_g(h)$。由 (2) 和
$$
 |E_p A-E_q A|^2\le 2(E_p A^2+E_q A^2)\mathcal H^2(p,q),
 \qquad \mathcal H^2(p,q)\le D_{\rm KL}(p\Vert q)
$$
分别取 $B$ 和 $W_{\rm obs}$，取较强者，得
$$
 \boxed{\begin{aligned}
 D_{\rm KL}(p_g^\eta\Vert p_0^\eta)&\asymp g^4+\eta^2\lambda^2g^2,\\
 D_{\rm KL}(p_g^\eta\Vert p_{-g}^\eta)&\asymp\eta^2\lambda^2g^2.
 \end{aligned}}                                                       \tag{7}
$$
同一结论对 KL 反向和 Hellinger 平方也成立。

独立重复时 KL 可加，等先验错误为 $(1-\mathrm{TV})/2$，Pinsker 给出 (1) 的成本下界。取两个统计量中期望间隔较大的一个，按两个假设下期望的中点判别其独立样本均值，Chebyshev 给匹配上界。对于复合备择 $\{g,-g\}$ 的有无耗散问题，使用交叉量时改为取样本均值的绝对值。方向判别在 $\eta\lambda=0$ 时两律相等。若手性符号贯穿全部重复且不重抽，此时不适用乘积律。由 R165，方向判别的错误率无论数据量多大都至少为 $(1-\eta)/2$。

**附带推论。** 只读第一分量且模型响应曲线、$k_N$ 均已知，(2) 给出任意固定 $0<h\le h_*$ 的密度估计。将 $B$ 的样本均值截到已知区间再按 $x=g^2$ 反演，固定置信度绝对误差 $\epsilon$ 需要 $O(\epsilon^{-2})$ 个独立双帧。反向取 $g=0$ 与 $g^2=3\epsilon/k_N$，只读第一分量在 (7) 等价于 $\lambda=0$ 时去掉无关噪声，故最坏情形有匹配下界。它不计响应曲线的取得成本。若不用标定曲线，另见[三帧与空间标定](SELF_CAL_ZH.md)。已知时钟有硬性最短间隔时，须能选到上述 $h$。大时滞不能直接外推，谐振子就可能有频率混叠。

## 5. 高噪声下的独立简证

若 $\min(\sigma_1^2,\sigma_2^2)>2T/r$，还有
$$
 \chi^2(p_g^\eta\Vert p_0^\eta)\asymp g^4+\eta^2\lambda^2g^2,\qquad
 \chi^2(p_g^\eta\Vert p_{-g}^\eta)\asymp\eta^2\lambda^2g^2.            \tag{8}
$$
这里 $\chi^2(p\Vert q)=\int(p-q)^2/q$ 为 Pearson 散度，不是物理易感度。记单帧噪声密度 $\varphi$，单帧的条件密度 $f_y(\phi)=\varphi(y-(U,\lambda V))$。有
$$
 p_{g,\lambda}(y,z)=\langle f_y,P_h^g f_z\rangle,\qquad
 \int \frac{\|f_y\|_{L^2(\mu)}^2}{\varphi(y)}dy
 = E_\mu\exp(U^2/\sigma_1^2+\lambda^2 V^2/\sigma_2^2)\le C .
$$
最后一步可引入两个独立标准高斯，将指数平方写成随机线性指数，再用强凸 Gibbs 线性投影的联合次高斯界。对 $\partial_\lambda f_y$ 同一积分仅在指数前多出
$V^2(\sigma_2^{-2}+\lambda^2 V^2\sigma_2^{-4})$，由严格余量仍有界。因此由第 2 节的半群导数界，测量双帧密度的 $\partial_g^2,\partial_g\partial_\lambda$ 在权重 $(\varphi(y)\varphi(z))^{-1}$ 的二范数均一致有界。取参数积分，与 (3) 同样使用偶性和矩形边界为零，混合密度差本身正比于 $\eta$。由第 4 节 Jensen 下界即得 (8) 上界，下界由 KL 不大于 Pearson 散度得到。第 3–4 节的结论不需要这一高噪条件。

## 6. 可独立复算的例子和竞争边界

取解析对照 $r=\Gamma=T=1,\ u=\kappa=0,\ h=1/2,\ \lambda=1,\ \sigma_1^2=\sigma_2^2=3$。这是可解 OU 对照，不承担相互作用证明。已知手性时两帧为四维高斯律，其跨帧协方差块为
$e^{-h}\left(\begin{smallmatrix}\cos(gh)&\sin(gh)\\-\sin(gh)&\cos(gh)\end{smallmatrix}\right)$。
符号混合后一般不再高斯。若 $C,D,B$ 表示三个中心高斯协方差矩阵，直接积分得
$$
 \int p_C p_D/p_B=
 \sqrt{\frac{\det B}{\det C\det D\det(C^{-1}+D^{-1}-B^{-1})}}
$$
（最后一个矩阵须正定）。取 $B$ 为平衡，$C,D$ 分取驱动 $g$ 或 $-g$，按混合权重展开，得到下表中的 $\chi^2(p_g^\eta\Vert p_0^\eta)$。

|$g$|$\eta=0$|$\eta=1/2$|
|---:|---:|---:|
|.100|$8.73344\,10^{-8}$|$2.94798\,10^{-5}$|
|.050|$5.46092\,10^{-9}$|$7.35817\,10^{-6}$|
|.025|$3.41347\,10^{-10}$|$1.83880\,10^{-6}$|

驱动减半时，两列分别约缩小 16 倍和 4 倍。[核验脚本](check_weak.py)使用 mpmath 的高精度算术检查混合高斯公式、逐点矩阵耗散、加权高斯导数及 84 组参数。运行 `python3 -B check_weak.py`。程序无需轨迹，也不替代对上文证明的独立检查。

已有文献中，[Dechant、Garnier-Brun 和 Sasa，PRL 131, 167101 (2023)](https://arxiv.org/pdf/2303.13038) 的二维受驱谐阱展示了无可见时间不对称的单坐标仍可用相关时间给出耗散下界。[Dieball 和 Godec](https://arxiv.org/html/2503.10599v1) 将相关不等式延伸到有限时间积分与瞬变。[Di Terlizzi，PRL 135, 237101 (2025)](https://arxiv.org/html/2502.07540v2) 式 (15)–(18) 由单坐标相关曲率给出动力学下界。在本文 $|g|\le\Gamma$ 时，第一通道的无测量噪声曲率非负，该文式 (18) 的这一坐标单项为零。[扩展时间反演理论](https://doi.org/10.1088/1742-5468/add0a2) 也已有一般场论框架。

本篇的具体增量是同一个耦合非高斯场、预设正帧距和同一硬件上的两个弱驱动判别代价，及其对体积、空间行、手性可靠度和第二增益的统一性。R165 的物理帧距限制随驱动趋零，R146 的求导模板需随精度缩短帧距。这里利用稳定的单时滞响应克服这两个限制，但不保证任意长的固定时滞都适用。查新为定向比对，尚不足以支持全面优先权断言。
