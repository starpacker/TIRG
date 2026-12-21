# 原五帧相机的 KL 与反演亲和度

连续稳态下，本盒中相机判别时间方向的 KL 与 Hellinger 距离平方有统一比较。在[联合账本](../joint/table.json)给出的 $I\le .0069$ 条件下，原 A、B 五帧分别满足

$$
 \boxed{4(1-\rho)\le I \le 1550(1-\rho)},\qquad
 I=D(P\Vert Q),\quad \rho=\int\sqrt{p q},\quad Q=\Theta_\#P .
$$

$\Theta$ 倒转帧序。因对称性及对数凸性，Chernoff 信息为 $-\log\rho$，由 $x\le-\log(1-x)\le x/(1-x)$ 得其落在 $[I/1550,I/(4-.0069)]$ 内。常数对本盒成立，无需估计似然比的正指数矩。对更大尺度，须另证白化后的对数 Sobolev 常数一致才可据此比较标度。

## 1　五帧白化与等周常数

把三个复模依次写成 $\sqrt2(\Re X_i,\Im X_i)$，使欧氏范数与正负 Fourier 模的联合能量一致。消去增益后，独立圆复高斯读出在此坐标中每个实分量的方差等于原复方差 $\nu_i$。[原相机](../../goal03r4_next/baseline.json)给出的三个方差依次为 $.0007476619160650642,.00043839161449976796,.0002236587457687685$，A、B 的三个模取相同壳。逐分量除以 $\sqrt{\nu_i}$ 可逆且与反演交换。此时

$$
 Y=U+Z,\qquad Z\sim N(0,I_{30})
$$

且 $Z$ 与干净信号 $U$ 独立。下文使用

$$
 \Lambda=22360>1+5/\min_i\nu_i .
$$

实场噪声为 $\sqrt2\,dW$。由[全局收缩](../burn/BERNSTEIN.md)，从固定初态在 $-T$ 开始，驱动路径改变量 $b$ 绝对连续时，任一帧的状态改变量满足

$$
 \|\delta X_t\|\le\sqrt2\int_{-T}^t e^{-(t-s)}\|\dot b_s\|\,ds
 \le\|\dot b\|_{L^2}.
$$

用线性插值的布朗路径近似，输入取各段独立标准正态增量，欧氏距离恰为上式的 $\|\dot b\|_{L^2}$。五帧拼接再加独立传感器噪声后，联合输入到 $Y$ 的 Lipschitz 常数至多 $\sqrt\Lambda$。加性噪声下减去驱动后为常微分方程，有限时段由紧集上的连续依赖及非爆炸可取网格极限，再由同步收缩取 $T\to\infty$。从而 $P$ 为这些高斯像的弱极限，满足

$$
 \operatorname{Ent}_P f^2\le2\Lambda E_P|\nabla f|^2,\quad
 P(B_s)\ge\Phi(\Phi^{-1}(P(B))+s/\sqrt\Lambda).                  \tag{1}
$$

$B_s$ 是闭集 $B$ 的闭 $s$ 邻域，$\Phi$ 为标准正态分布函数。第一式在有限维由高斯 LSI 与链式法则即得，先对光滑紧支撑函数取弱极限，截断和光滑化后可用 Lipschitz 函数。高斯 LSI 也可由 [OU 熵积分](../record_check/REVIEW.md) 取漂移 $-x$ 得到。第二式对高斯像使用原像的 $s/\sqrt\Lambda$ 邻域。传到弱极限时先对 $B$ 的开 $\delta$ 邻域取质量下极限，扩大 $s-\delta$ 后包含在闭 $B_s$ 内，对后者取质量上极限，再令 $\delta\downarrow0$。

这里给出有限维高斯等周步骤。令 $\gamma$ 为标准高斯，$P_t$ 为 OU 作用子，$J=\varphi\circ\Phi^{-1}$，$\varphi$ 为标准高斯密度，$JJ''=-1$。对光滑 $f$，$\epsilon\le f\le1-\epsilon$，令 $u=P_t f$, $p=\nabla u$, $H(u,p)=\sqrt{J(u)^2+|p|^2}$。由 $p_t=(\Delta-x\cdot\nabla)p-p$ 及分部积分，

$$
 \frac d{dt}\gamma H=-\gamma\left[
  \sum_i D^2 H[(\partial_i u,\partial_i p)]^{\otimes2}
       +H_p\cdot p\right]\le0 .
$$

方括号中范数的 Hessian 项非负，复合产生的 $JJ''|p|^2/H$ 与 $H_p\cdot p$ 抵消。取长时极限给 $J(\gamma f)\le\gamma H(f,\nabla f)$。由卷积逼近及去掉 $\epsilon$ 后可取 $f=(1-d_B/s)_+$，其梯度几乎处处仅在 $0<d_B<s$ 非零。故 $J(\gamma B)\le\liminf_{s\downarrow0}(\gamma B_s-\gamma B)/s$。应用于每个 $B_t$，单调函数 $\Phi^{-1}(\gamma B_t)$ 的导数几乎处处至少一，其增量不小于导数的积分。这给出所需高斯等周式。

## 2　一般的统一比较

写 $L=\log(p/q)$、$H=1-\rho$。反演配对给出

$$
 I=\int_{L>0}f(L)\,dP,\quad H=\int_{L>0}g(L)\,dP,\quad
 f(l)=l(1-e^{-l}),\quad g(l)=(1-e^{-l/2})^2 .
$$

$f/g=l\coth(l/4)$ 从 4 单调上升。对任意 $r>0$ 设 $A=\{L>r\},\ a_0=P(A),\ h=-\log a_0,\ v=E_P[L-r\mid A]$。由于小于 $r$ 的部分比值至多 $r/g(r)$，其余部分有 $\int_A f\,dP\le a_0(r+v)$ 与 $\int_A g\,dP\ge a_0g(r)$，

$$
 4H\le I\le H(r+v)/g(r).                                        \tag{2}
$$

当 $a_0=0$ 直接取 $v=0$。若要排除 $I>C H$，只需处理 $h>\log(C g(r)/I_{\max})$，因为 $H\ge a_0g(r)$。对固定维数、统一 LSI 且反演前后均值相同的高斯读出族，取独立同律 $U,U'$，则联合凸性和 Poincaré 给

$$
 I\le E\|U-\Theta U'\|^2/2=\operatorname{tr}\operatorname{Cov}(U)
 \le d(\Lambda-1).
$$

这已给一般有限 $I_{\max}$。以下本盒以联合账本上端代替。

任一高斯卷积密度 $p$ 的得分 $S_p=\nabla\log p=-E[Z\mid Y]$，故

$$
 E_P e^{t|S_p|^2}\le e^{b},\qquad b=-\tfrac d2\log(1-2t),\quad 0<t<1/2 .
$$

$q$ 同理。$\log p(x)+|x|^2/2$ 为凸函数，因其为线性指数积分的对数加常数。令

$$
 T^2=(h+r+b+\log(1/\epsilon))/t,\quad B=\{L\le r, |S_q|\le T\}.
$$

由于 $P(L\le r, |S_q|>T)\le e^r Q(|S_q|>T)$，有 $P(B^c)\le(1+\epsilon)e^{-h}$。令 $D=d_B$，在 $x\in A$ 取最近 $y\in B$，用 $\log q$ 在 $y$ 的下切式和 $\log p$ 在 $x$ 的下切式可得

$$
 L(x)-r\le (|S_p(x)|+T)D+D^2 .
$$

梯度 $\nabla D$ 几乎处处在 $B$ 上消失。把 $D^2$ 作密度归一化，其相对熵至少为 $-\log P(B^c)$。结合 (1)，

$$
 E_P[D^2\mid A]\le m(h)=\frac{2\Lambda(1+\epsilon)}{h-\log(1+\epsilon)},\quad
 v\le m(h)+\sqrt{m(h)}\big[\sqrt{(h+b)/t}+T\big].               \tag{3}
$$

最后一式用 Cauchy 和条件 Jensen 的得分平方上界。只需 $h>\log(1+\epsilon)$，右端随 $h$ 递减。固定任一更大的 $h_0$，取 $C$ 至少为 $e^{h_0}I_{\max}/g(r)$ 和将 (3) 的 $h_0$ 代入 (2) 所得常数的最大值，就有一般的统一比较。此段只需 LSI。

本盒取 $r=12,t=.38,\epsilon=.006,h_0=12.31$。若 $I>1550H$，则 $h>h_0$。单用 (3) 已给上端 $4961.914$，对于 $h\ge96$ 改为 $1274.813$。

## 3　中间尾部的加强

令 $\delta=.001$，$M=(2\pi)^{-15}$。将 $B$ 再交上 $\{\log(M/p)\le K\}$，取

$$
 R^2=4\Lambda(h+\log(2/\delta)+15\log2),\quad
 K=h+\log(2/\delta)+15\log(R^2/2)-\log(15!).
$$

由 (1) 对 $f=e^{s\cdot Y/2}$ 用 LSI，沿 $s$ 的射线积分得 $E e^{s\cdot(Y-EY)}\le e^{\Lambda |s|^2/2}$，可先截断线性函数再取极限。再平均 $s\sim N(0,I_{30}/(2\Lambda))$ 得 $E e^{\|Y-EY\|^2/(4\Lambda)}\le 2^{15}$。半径 $R$ 球外至多付 $\delta e^{-h}/2$，球内密度小于 $M e^{-K}$ 的部分至多付 $e^{-K}(R^2/2)^{15}/15!$。从而 $P(B^c)\le F e^{-h}$，$F=1+\epsilon+\delta$。由 $p(x)\le M$，仅需在最近点 $y$ 对 $\log q$ 用下切式，

$$
 v\le K+T E[D\mid A]+\tfrac12 E[D^2\mid A].
$$

写 $\bar\Phi=1-\Phi$。选 $a$ 使 $\bar\Phi(a)\ge F e^{-h}$。由 (1) 及正态风险率 $u(a)=\varphi(a)/\bar\Phi(a)$ 递增，

$$
 P(D>s\mid A)\le F\frac{\bar\Phi(a+s/\sqrt\Lambda)}{\bar\Phi(a)} .
$$

确实，先取 $\bar\Phi(a_*)=F e^{-h}$ 后再将 $a_*$ 换成更小的 $a$。风险率导数 $u'=u(u-a)>0$ 可由 $u$ 为标准正态超过 $a$ 的条件均值看出。积分得

$$
 E[D\mid A]\le F\sqrt\Lambda (u(a)-a),\qquad
 E[D^2\mid A]\le F\Lambda (1+a^2-au(a)).
$$

按 $[12.31,13,15,20,30,45,70,96]$ 分七格。每格用左端验证 $a$，用右端上包 $T,K$。代入 (2) 后最坏上端 $1515.280$，联同 (3) 与反设矛盾。

## 4　复算与范围

在仓库根运行 `python -B -X utf8 goal03_dynamic/lsi_ratio/check.py`。脚本读取既有噪声常数和联合上端，无抽样。对数用缩放和正项级数余项，根号用整数平方根，$g(r)$ 用正指数 Taylor 下界给下端。验证 $a$ 时取 $\pi<22/7$，此式也可由 $\int_0^1 x^4(1-x)^4/(1+x^2)\,dx=22/7-\pi>0$ 核对。令 $M_j=\int_0^\infty x^j e^{-ax-x^2/2}dx$，分部积分给 $aM_0+M_1=1$ 与 $aM_j+M_{j+1}=jM_{j-1}$。各矩为正，故 $1/u=M_0=1/(a+1/(a+2/(a+\cdots)))$ 截至分子 31、32 分别为下、上界。[输出](check.json)的格点检验与上端均向上舍入。

本比较不增加联合账本的统计风险，仍依赖其给出的连续稳态 KL 上端。它没有处理 Gibbs 准备和积分时间步的偏差，也未建立原 A/B 差异的判别精度。推广到临界族需独立控制该族的白化尺度和 LSI。
