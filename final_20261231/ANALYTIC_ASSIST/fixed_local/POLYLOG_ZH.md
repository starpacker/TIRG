# 平稳参考轨道的自洽改进，真实全态对数 Sobolev 和静态方向达到对数幂尺度

本篇保持原 M1 的尖球、真实稳态、驱动和零外场。$V=R^3$，$\ell=1+\log V$，$D=1/V$，$\beta=-\tau\in[0,.234]$，$G=I-.065K$，$H=G^{-1}$，$K=-\Delta$。空间平均归一化，$P$ 为原球投影，$P_t$ 为真实标量半群。实际漂移和噪声为
$$
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\qquad a=.18\sqrt3,\qquad
 dX=b(X)dt+\sqrt{2D}\,dW .
$$
本文仅用 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 及先前轮次的稳态矩、已建立的共同度量、正时间预热和短窗创新，不把已有的次幂谱隙用作引导假设。

**结论。** 存在与盒长和质量无关的固定有限幂 $b>0$ 及常数 $c,C>0$，使在所有充分大 $R$、$0\le\beta\le c\ell^{-b}$ 时，
$$
 \operatorname{Ent}_\mu(f^2)\le C D\ell^b E_\mu\|\partial_X f\|^2,
 \qquad
 E_\mu[\|Xu\|^2+D\|\partial_Xu\|_{\rm HS}^2]\ge c\ell^{-b} E_\mu\|u\|^2. \tag{1}
$$
$u$ 可依赖全场和位置，静态下界无空间梯度费用。减小质量窗前的常数，真实全向量 Bochner 形式和标量半群均有正的净收缩下界 $c'\ell^{-b}$。特别地 $V\operatorname{Var}_\mu(q)\le C\ell^b$，其中 $q=\int X$。结论把 [次幂窗口](ENTROPY_ZH.md) 推进到对数幂窗口。**系数没有针对实测尺寸优化，质量窗口仍趋于零**，不能用于宣告固定负质量处的临界判定。

本证明分三步。先在仅约束一条参考轨道的事件上收缩所有同步差。然后借助带控制的真实过程，把事件失败对距离浓缩的影响限制在一个可吸收的加性误差。最后在场的上确界阈值、质量参数两条连续路径上分别改进稳态尾界。后两步没有假定每一个初态都能触发同一个高概率好事件。

## 1. 精确陈述单块假设

先固定阈值 $L$，范围 $\ell^m\le L\le V$，其中取 $m=2000$。令
$$
 A=\ell L^{1/10},\qquad B=\ell^{500},\qquad
 \lambda=c_0 A^{-6}B^{-2}.
$$
$c_0$ 是可以缩小的固定正数。取物理边长在 $[A/2,A]$ 的立方分割，记块为 $Q$，$I=[2/3,1]$。所有充分大 $R$ 均有 $10A<\pi R$。对同一 Brownian 路径上从 $x,y$ 开始的解记 $X,Y$。先假定参考解满足事件
$$
 \sup_{s\in[0,1]}\|X_s\|_\infty\le 2L,\qquad
 \int_I\int_Q X_s^2\ge c_1 |Q|\quad\hbox{对每一块 }Q .\tag{2}
$$
$c_1$ 为 [逐路径估计](QUENCHED_ZH.md) 第 1 节式 (3) 的块质量下界常数（该文记作 $c_3$）。我们证明，事件 (2) 上对每个 $y$ 都有
$$
 \|Y_1-X_1\|_H\le e^{\beta-\lambda}\|y-x\|_H .\tag{3}
$$
这是**实际同步差**的估计。这里不声称对任意 $y$ 轨道上的整个变分矩阵使用同一个事件。失败时仍有粗界 $e^\beta$，且径向比较给任意两初态的末端差的绝对上界 $C$。

## 2. 前向差的四次费用与乘积导数

令 $\delta=Y-X$，$u=e^{-\beta s}\delta$，$w=Hu$，$N=\|u_0\|_H^2$，
$$
 E_s=\|\nabla w\|^2+\|Xw\|^2+\|\delta w\|^2,\qquad
 \mathcal D=\int_I E_s ds .
$$
此处省略同一时刻下标。由逐场共同度量对 $Z=X+\theta\delta$ 沿 $\theta\in[0,1]$ 作平均，
$$
 -\tfrac{d}{ds}\|u\|_H^2\ge c E_s,\qquad
 \|w\|^2+\|u\|^2\le C N.
$$
使用了 $\int_0^1 Z^2d\theta\ge c(X^2+\delta^2)$。另有
$$
 \|w\|_4^2+\|\delta\|_4^2+\|u\|_4^2\le C\sqrt{E_s}. \tag{4}
$$
确实，带限的 $K$ 在四范数上满足 $\|Kw\|_4\le3\|w\|_4$，由逐坐标带宽 1 的一维 Bernstein 不等式两次应用得到。亦可在每个坐标用 $\partial_{rr}$ 的平移表示，其绝对权重之和为 1，来自 $\xi^2$ 在 $[-1,1]$ 上的余弦级数。故 $\|\delta w\|_2\ge e^{\beta s}(1-3\cdot.065)\|w\|_4^2$。不需要 $Y$ 的场上确界。

对任一保留测试 $b$，前向弱式是
$$
 \langle u',b\rangle=\mathcal L_s(b)
 =-9\langle\nabla u,\nabla b\rangle-
 \int_0^1\left[\tfrac16\int Zu\,Zb
  +2a\int Z(\nabla u\cdot\nabla b+b\Delta u)\right]d\theta .\tag{5}
$$
下面只将左边用于保留测试。右边也在一般光滑测试上定义。

需要 [乘积导数估计](SUBPOWER_ZH.md) 的局部版本。对固定 $0\le j=|\nu|\le168$，
$$
 \|X\partial_r^\nu w\|_2
 \le C_j\ell^j (\|Xw\|_2+L^{-8}\|w\|_2). \tag{6}
$$
为核对，取 $M(f)(r)=\int V(1+d(r,z))^{-6}|f(z)|dz$。任一实单位方向、单位复盘内的全纯延拓分别有界于 $C L$、$C M(w)(r)$，其乘积有界于 $C M(Xw)(r)$。这是带宽 1、1、2 的光滑再生核估计。用上篇第 1 节的 Poisson 核下界和 Jensen，在半径 $1/\ell$ 上，
$$
 |X(r)w(r+\zeta e)|
 \le C M(Xw)(r)^\theta [L M(w)(r)]^{1-\theta}
 \le C[M(Xw)(r)+L^{-8}M(w)(r)]
$$
其中 $\theta=(1-1/\ell)/(1+1/\ell)$，用到 $L^{9(1-\theta)}\le e^{18}$。再作 Cauchy 导数估计、极化和二范数积分即得 (6)。此处的 $\theta$ 仅是复盘估计系数，下文恢复为线段插值变量。结合 (4) 和固定阶带限导数界，对于 $Z=X+\theta\delta$ 亦有
$$
 \|Z\partial_r^\nu w\|_2\le C_j\ell^j (\sqrt{E_s}+L^{-8}\sqrt N).
$$
$\delta$ 部分只用空间 Hölder 与 (4)。

## 3. 局部能量与球界误差的聚合

固定 $p=40$，$T=(I-K)^p$，$v=T u$。由上述估计，
$$
 \|v-u\|^2+\|\nabla v\|^2\le C E_s,\qquad
 \|Xv\|^2\le C B(E_s+L^{-16}N). \tag{7}
$$
对 $a_0=A,4A$，取固定光滑非负函数 $\chi$，单位球内为 1，半径 2 外为零，$\chi_y(r)=\chi((r-y)/a_0)$ 按环面周期化。对 $g=\partial_r^\nu v$，$|\nu|\le2$，设 $I_g(y)=\int\chi_y g^2$。证明
$$
 \int |I_g'(y)|dy
 \le C\frac{A^3}{V} B\left(E_s+\sqrt{N E_s}+L^{-8}N\right). \tag{8}
$$
撇号只表示时间导数。令 $\theta_y$ 为它的符号，取 $\alpha(r)=\int\theta_y\chi_y(r)dy$。有
$$
 \|\partial^\gamma\alpha\|_\infty\le C_\gamma (A^3/V)A^{-|\gamma|}.
$$
符号只在每个固定时刻作对偶，不对符号求导。写 $b=T(-\partial_r)^\nu(\alpha g)$，则
$$
 \tfrac12\int|I_g'(y)|dy=\mathcal L_s(b)-\mathcal L_s((I-P)b). \tag{9}
$$
这是把球面误差先在各中心聚合再估计的关键，不能对每个中心分别损失一个体积因子。

主项中，$b,\nabla b,\Delta b$ 都是有限次 Leibniz 和，乘 $\alpha$ 的导数后，$w$ 的导数阶数最多 $4p+2|\nu|+2+2=168$。其中 (5) 需要以 $Z$ 相乘的只有 $b,\nabla b$。更明确地，设 $P_0=A^3/V$，则
$$
 \|b\|_{H^2}\le C P_0\sqrt N,\quad
 \|Zb\|_2+\|Z\nabla b\|_2\le C P_0\ell^{168}(\sqrt{E_s}+L^{-8}\sqrt N).
$$
又 $\|Zu\|_2\le C\ell^2(\sqrt{E_s}+L^{-8}\sqrt N)$，而
$\|\Delta u\|_2+\|\nabla u\|_2\le C\sqrt{E_s}$。逐项代回 (5)，主项由 (8) 的右侧控制。幂 $\ell^{500}$ 足以支付两个不超过 168 阶的导数损失。

**球面误差。** 在普通欧氏频率 $k$ 上取符号
$$
 r(k)=\mathbf1_{|k|>1}(1-|k|^2)^p(-ik)^\nu (1+|k|^2)^{-(p+6)} .
$$
连续到 39 阶，至多 26 阶的每个偏导在整个空间绝对可积。无穷远处原函数至多 $O(|k|^{-10})$，求导继续改善。其欧氏逆变换 $R_0$ 满足 $\int |R_0(z)|(1+|z|)^{20}dz<\infty$，由积分分部 26 次得到。它作用于周期函数时可在欧氏空间对周期延拓卷积。对任意保留函数 $h$，$|\kappa|<20$，
$$
 \int z^\kappa R_0(z)h(r-z)dz=0
$$
因为相应符号导数在闭球内为零。现有
$$
 (I-P)b=R_0*[(I+K)^{p+6}(\alpha g)] .
$$
用 Leibniz 展开，每项为 $R_0*[(\partial^\gamma\alpha)h]$，其中 $h$ 仍保留，是 $g$ 的某固定阶导数。在卷积积分内将 $\partial^\gamma\alpha(r-z)$ 对 $z$ 展开到 19 次，所有多项式项精确消失。余项由 $C(A^3/V) A^{-20}|z|^{20}$ 控制。由 Young，连同额外至多两次空间微分，对 $q=2,4$ 都有
$$
 \|(I-P)b\|_{W^{2,q}}\le C(A^3/V) A^{-20}\|u\|_q .
$$
其中额外微分先作用于乘积 $(\partial^\gamma\alpha)h$，再作 Taylor 展开。这里只对已带限的函数及其导数用光滑再生核，不用尖球在四范数上的乘子界。于是球外误差乘 $Z$ 的二范数至多
$$
 C(A^3/V)A^{-20}\big(L\sqrt N+\sqrt{E_s}\big),
$$
一阶导数乘 $Z$ 也有同界。代入 (5)，由 $A^{-20}L\le1$ 和 (6) 得 (8)。所有常数只依赖固定阶数，不随 $L,R$ 变化。

## 4. 热质量给同步差收缩

重复 [逐路径估计](QUENCHED_ZH.md) 第 4 节的空间平均步骤，此处窗在物理空间紧支撑，故无需远尾余项。具体地，$H_s(y)=I_{v,s}(y)/\int\chi_y$ 取 $a_0=A$，令
$$
 D(y)=\int_I |H_s'(y)|ds,\quad
 B(y)=\sup_{s\in I}\sup_{d(r,y),d(q,y)\le2A}|v_s(r)-v_s(q)|^2.
$$
由大球减平均的 Sobolev–Poincaré 和单位球嵌入，$B(y)$ 至多为 $C V\sum_{1\le|\nu|\le2}\sup_I I_{\partial^\nu v,s}(y)$，此处 $a_0=4A$。时间上确界用平均加绝对变化积分控制。由 (7)–(8)，
$$
 \int[B(y)+D(y)]dy\le C A^3B(\mathcal D+\sqrt{N\mathcal D}+L^{-8}N).
$$
取 $s_0\in I$ 使 $E_{s_0}\le3\mathcal D$。同一块上的 $r,y$ 和任意 $s\in I$ 满足
$$
 |v_{s_0}(y)|^2\le C\left[|v_s(r)|^2+B(y)+D(y)\right]
$$
因为先用 $H_{s_0}(y)$，再换到 $H_s(y)$，两端用空间波动。对每块按 (2) 里的 $X_s(r)^2$ 质量归一化平均，最后对 $y$ 积分，得到
$$
 \|u_1\|_H^2\le \|u_{s_0}\|_H^2\le
 C A^3 B(\mathcal D+\sqrt{N\mathcal D}+L^{-8}N). \tag{10}
$$
这里 (7) 已支付 $\int_I\|X_s v_s\|^2ds$ 和 $v_{s_0}-u_{s_0}$ 的代价。

于是 $A^3 B L^{-8}=\ell^{503}L^{-77/10}=o(1)$。若 $\|u_1\|_H^2>N/2$，则 (10) 给 $\mathcal D\ge c A^{-6}B^{-2} N$。由原耗散 $N-\|u_1\|_H^2\ge c\mathcal D$，缩小 $c_0$ 后得到 (3)，另一种情形直接成立。

## 5. 只从稳态出发控制参考事件

现在暂设
$$
 \mu(\|X\|_\infty>L)\le V^{-30}. \tag{11}
$$
则从稳态出发，(2) 失败的概率不超过 $V^{-18}$。块质量部分直接用 [逐路径估计](QUENCHED_ZH.md) 第 1 节的条件浓缩。此处只需要 $A\ge\ell$、$A/\ell\to\infty$ 且 $A=o(R)$，即每个块的半边长内核尾可控，$A^3\gg\ell$，并合后失败概率仍小于 $V^{-30}$。

为处理场上确界，取时间网格步长不超过 $V^{-8}$，网格点个数至多 $2V^8$。由平稳性和 (11)，所有网格值不超过 $L$ 的失败概率至多 $2V^{-22}$。若各网格值不超过 $L$，则在每个子段首次达到 $2L$ 之前，漂移的空间上确界至多 $C\sqrt V(1+L^3)$，用带限导数和 $P$ 的二范数收缩，因 $L\le V$，该漂移在一段的积分小于 $L/4$。布朗增量在每个固定物理点方差率为 $2N_{\rm modes}/V\le 8.8$，固定足够细的 $O(V)$ 个物理网格点控制连续上确界。反射原理和并合界给任一子段连续噪声增量超过 $L/4$ 的总失败概率小于 $V^{-30}$。故有上述事件概率。

## 6. 控制成本与坏事件相加

假设 $\beta\le b_*\lambda$，其中 $0<b_*\le1/4$ 还可缩小，另取 $c_0\le1/4$。对任意 $\nu\ll\mu$，写 $H_\nu=D_{\rm KL}(\nu\|\mu)$。下面证明
$$
 W_{2,H}^2(\nu,\mu)\le C\frac D\lambda H_\nu+C\frac{V^{-18}}\lambda .\tag{12}
$$
这里 $W_{2,H}$ 的二次代价使用 $H$ 范数。

取整数时间 $n\ge2$。从稳态出发，将真实路径按终态密度 $g=d\nu/d\mu$ 倾斜。先取光滑有界且有正下界的 $g$。在倾斜律下，过程 $Y$ 的初态密度为 $P_n g$，动态为
$$
 dY_s=b(Y_s)ds+\sqrt{2D}(dW_s+\theta_s ds),
 \qquad E\int_0^n|\theta_s|^2ds\le2 H_\nu.
$$
这里 $W$ 在新律下是 Brownian，$\theta_s=\sqrt{2D}\,\partial\log P_{n-s}g(Y_s)$。以 $P_{n-s}g(Y_s)$ 的密度鞅和 Itô 熵恒等式即可核对，成本还可减去初态熵。另取独立稳态参考初态 $X_0$，用同一个新律下的 $W$ 驱动无控制 $X$。则 $X$ 每步边缘仍为 $\mu$，即使控制依赖既往历史也不影响它的失败概率。

以下 $a_j$ 表示控制费用，与第 3 节的空间尺度无关。写 $d_j=\|Y_j-X_j\|_H$，$a_j=\int_j^{j+1}|\theta_s|^2ds$。在第 $j$ 步以相同 $W$ 从 $Y_j$ 运行无控制解 $\widetilde Y$，粗同步比较给
$$
 \|Y_{j+1}-\widetilde Y_{j+1}\|_H\le C\sqrt{D a_j}.
$$
令 $F_j$ 为参考块 (2) 的失败事件。好事件上 $\|\widetilde Y_{j+1}-X_{j+1}\|_H\le e^{-3\lambda/4}d_j$。失败时，**直接对无控制差用一单位后的径向绝对上界**，得 $\|\widetilde Y_{j+1}-X_{j+1}\|_H\le C$。因此无须令 $F_j$ 与 $d_j$ 独立，Young 给
$$
 E d_{j+1}^2\le(1-c\lambda)E d_j^2+C V^{-18}+ C (D/\lambda) E a_j .
$$
第一个单位时间不论事件都可用 $E d_1^2\le C+C D E a_0$。由总控制成本，迭代后 $E d_n^2\le C e^{-c\lambda(n-1)}+C V^{-18}/\lambda+C(D/\lambda)H_\nu$。两个末端边缘恰为 $\nu,\mu$，这里每个 $n$ 的耦合可不同，两边缘始终相同。令 $n\to\infty$ 即得 (12)。一般有限熵密度可作截断、平滑和正下界逼近，以弱收敛、熵收敛和运输成本下半连续性延拓。

对任意 $H$ 范数下的 1-Lipschitz 函数 $F$，令 $\nu$ 是 $\mu$ 在 $\{F-EF\ge r\}$ 上的条件律。则 $W_{2,H}\ge r$，熵为该事件概率的负对数。(12) 给出双侧尾界
$$
 \Pr_\mu(|F-EF|\ge r)\le 2\exp(C V^{-17}-c\lambda r^2/D). \tag{13}
$$
加性误差经除以 $D$ 仍很小。这里的距离浓缩是单份稳态的结论，不对无界个数的副本使用同一个坏事件并合界。

## 7. 在阈值和质量上先后连续延伸

对单点 $X(r)$，Lipschitz 常数至多 $C\sqrt V$。真实稳态唯一且空间平移不变，固定窗的四次矩上界给 $|E X(r)|\le C$。故由 (13) 和 $O(V)$ 个点的带限网格，
$$
 \mu(\|X\|_\infty>L)\le C V e^{-c\lambda L^2}<V^{-31} .\tag{14}
$$
严格改进在充分大 $R$ 一致成立，因为
$$
 \lambda=c_0\ell^{-1006}L^{-3/5},\qquad
 \lambda L^2=c_0\ell^{-1006}L^{7/5}\ge c_0\ell^{1794}.
$$

先令 $\beta=0$。此时 $\beta\le b_*\lambda$ 对所有阈值都成立。在 $L=V$，由 $\|X\|_\infty\le C\sqrt V\|X\|$ 和任意固定阶的全局矩直接得到 (11)，例如取 80 阶。固定有限盒的稳态有光滑密度，连续的范数 $\|X\|_\infty$ 在每个正半径的等值面均为零测度。因此若从 $V$ 向下到 $\ell^{2000}$ 之间有第一次达到 $V^{-30}$ 的阈值，就与 (14) 矛盾。至此验证了 $\beta=0$、$L=\ell^{2000}$ 下的 (11)。

再固定 $L=\ell^{2000}$，于是 $\lambda=c_0\ell^{-2206}$。每个固定盒的真实稳态对 $\beta$ 弱连续。为核对，参数紧窗的一致矩界给紧性，有限时间的转移对起点和参数在紧集上连续，由局部 Lipschitz 及径向矩局部化得到。任何弱极限均为目标参数下的不变测度，再用唯一性。因阈值边界为零测度，(11) 的左侧也连续。沿 $[0,b_*\lambda]$ 重复同一首次达到论证，得到整个区间的 (11) 和 (13)。**没有假设最优谱隙或最优对数 Sobolev 常数依赖质量连续**。

## 8. 从单份浓缩到无缺陷不等式

由 (13)，对任一 $\mu(B)\ge1/2$，距离函数先用下尾给 $E d_H(\cdot,B)\le C\sqrt{D/\lambda}$，再用上尾积分，得到
$$
 E_\mu \exp\big(c_2\lambda\, d_H(\cdot,B)^2/D\big)\le C_2 . \tag{15}
$$
以下 $T$ 是半群时间。取 $T=L_0/\lambda$，先令固定 $L_0$ 充分大，再缩小 $b_*$，使 $e^{2 b_* L_0}/L_0\le c_2$。由 [真实漂移的耦合估计](ENTROPY_ZH.md) 第 2 节，
$$
 |P_T f(x)|^2\le P_T |f|^2(y) \exp(a_T d_H(x,y)^2),\qquad
 a_T=\frac{e^{2\beta T}}{2DT}\le \frac{c_2\lambda}{2D}.
$$
对 $\|f\|_2=1$，取 $B=\{P_T |f|^2\le2\}$，有 $\mu(B)\ge1/2$。故 $\|P_T\|_{2\to4}\le C$。在 $1\to1$ 与 $2\to4$ 之间插值并对密度在 1 处求导，如同上述文件第 3 节，但保留常数，得到
$$
 \operatorname{Ent}_\mu(P_T g)\le(2/3)\operatorname{Ent}_\mu(g)+C E g.
$$
点起始转移的高斯对数 Sobolev 常数至多 $C D T e^{2\beta T}\le C D/\lambda$。积分条件熵不等式给
$$
 \operatorname{Ent}_\mu(f^2)\le C(D/\lambda)E\|\partial_X f\|^2+C E f^2. \tag{16}
$$

再证明去掉缺陷所需的 Poincaré。不妨 $E f=0$、$E f^2=1$，$f$ 实。记 $h=P_T f$，$m$ 是其中位数，$V_y=P_T f^2(y)-h(y)^2$。对 $f-h(y)$ 用上面同一耦合估计，
$$
 |h(x)-h(y)|\le\sqrt{V_y}\exp(a_T d_H(x,y)^2/2).
$$
当 $h(y)>m$，对所有 $h(x)\le m$ 的点取下确界；另一侧相反。用 (15) 和 Cauchy 得 $\|h-m\|_1\le C(E V_y)^{1/2}$。又 $\|h-m\|_4\le C$，插值得 $\|h-m\|_2\le C(E V_y)^{1/6}$。由于 $1=E V_y+\operatorname{Var} h$，必有 $E V_y\ge c$。另一方面点起始的转移 Poincaré 给 $E V_y\le C(D/\lambda)E\|\partial_X f\|^2$。这证明真实稳态的 Poincaré 常数至多 $C D/\lambda$。

用 Rothaus 平移不等式
$$
 \operatorname{Ent}(f^2)\le\operatorname{Ent}((f-E f)^2)+2\operatorname{Var} f
$$
与 (16)、Poincaré 即得 (1) 的首式，$b=2206$。第二式逐位置用真实稳态热噪声重叠和这一 Poincaré，见 [静态全向量](ENTROPY_ZH.md) 第 4 节。最后，[共同度量配方](../response/RESPONSE_ZH.md) 的势项和场梯度项具有固定正系数，减去 $\beta M(u)$ 后，只要再缩小 $c$ 使 $\beta$ 不超过该下界的一半，便有开头所述的真实全向量净收缩。标量半群则直接用不变性、Poincaré 和方差耗散。所有常数均可取与体积和本窗口质量无关。[确定性复核](check_polylog.py) 检查阶数与幂次。该大幂仅作存在性证明，无意估计真实物理指数。无新增物理积分、模拟或确认集访问。
