# 固定旧帧距的定量证书，无需极端大振幅

[两帧定理](TWO_FRAMES_ZH.md)对任意非零驱动成立，但不指定好用的帧距。下面对[已有参数](../observable_arrow/RING_TRUTH_ZH.md)中的 A、C 另给一条独立证明。这里的 $h=0.75$ 沿用原三帧诊断，取第 1、3 帧，实际曝光间距 $t=2h=1.5$。固定原噪声标准差 0.4。**本检验截幅为 5**，不同于历史诊断的 2。未把历史数据重判为通过。比较对象为真实连续平稳场，整个计算不使用数值轨迹。

设 $q=2d$，周期格点各边长至少三，$c=q\kappa$。保留原环的 $c$，即维数改变时每边强度相应变化。对任意这样的体积，令 $f(y)=\max(-5,\min(5,y))$，有下列严格保守界。

|组|$(m,c,u,D,\lvert b\rvert)$|$-E[f(Y_0) f(Y_{1.5})]$ 下界 $\delta$|单点 $ \sigma_{0.75}$ 下界|全场 $\sigma_{0.75}/N$ 下界|
|---|---|---:|---:|---:|
|A|$(1.1,0.6,0.25,0.70,0.90)$|0.007|0.0007466|$1.97979\times10^{-7}$|
|C|$(1.4,0.4,0.15,0.60,1.05)$|0.050|0.0053333|$1.010101\times10^{-5}$|

单点及全场的下界适用于[原定理](../fixed_axis/THREE_FRAMES_ZH.md)内任意兼容全偶 Markov 解释，前提是分别精确匹配单站两端或全场两端联合律，并具有共同半步隐核。成本按单位时间计，完整路径率也至少为此值。额外要求未来满足[条件次高斯界](LOCAL_ZH.md)且 $K\le0.782675$ 时，A 组密度下界提高至 0.0238498。原 A 过程满足这个额外条件，不能默认所有解释都满足。B 组和弱驱动组未从以下估计获得相同帧距的证书。

## 1. 静态矩的严格包围

用 $a=m+c$，$U=Ex_o^2$，$J=E p_{o,x}^2=a+4uU$。分部及 Cauchy 给 $UJ\ge1$。另一方向需要比 $1/m$ 更细的上界。记 $\mathcal A$ 为邻接矩阵，$C_{ij}=E[x_i x_j]$，引入无边耦合、但二次系数取 $a$ 的单站径向积分
$$
 I_n=\int_0^\infty s^n e^{-as-us^2}ds,\qquad s=|z|^2/2,\qquad \alpha=I_0/I_1 .
$$

在全 Gibbs 积分中，将所有 $\exp(\kappa x_i x_j)$、$\exp(\kappa y_i y_j)$ 展成幂级数。绝对值级数由四次势控制，可交换积分与和。保留下来的各坐标偶次单项式积分非负。因此 $C_{ij}\ge0$。插入 $x_i x_j$ 后，非零项在 $i$ 点的次数至少为 2 且为偶数。若次数为 $2n$，再乘 $|z_i|^2$ 使该点积分乘 $2I_{n+1}/I_n\ge2I_2/I_1$，这里用矩的对数凸性。零项也仍为零。由 Gibbs 分部和 $a+2u I_2/I_1=\alpha$，逐元素有
$$
 (\alpha I-\kappa\mathcal A)C\ \le\ I .
$$
当 $\alpha>c$，左矩阵的逆逐元素非负。取对角元并将逆的 Neumann 展开保留头两项，因 $\mathcal A_{oo}=0$、$\|\mathcal A e_o\|^2=q$、$q\kappa^2\le c^2/2$，
$$
 U\le \frac1\alpha+\frac{c^2}{2\alpha^2(\alpha-c)} .
$$
令 $r_n=I_{n+1}/I_n$，则 $r_n=(n+1)/(a+2u r_{n+1})$。从 $0\le r_{40}\le41/a$ 向下做有理区间递推，得 A 的 $0.4620\le U\le0.4946$、C 的 $0.4790\le U\le0.4934$。

## 2. 精确拆出线性传播和非线性余项

在复 Hilbert 空间取 $\langle v,w\rangle=E[\bar v w]/2$。令 $z=z_o,\ p=p_o,\ \lambda=-D+\mathrm i b,\ r=p-z/U$。则 $\langle z,r\rangle=0$，$\|r\|^2=J-1/U$。设 $\mathcal C(t)=\langle z,P_t z\rangle$。由 $Lz=\lambda p,\ L^*z=\bar\lambda p$，
$$
 (\partial_t-\lambda/U)\mathcal C(t)=\lambda\langle z,P_t r\rangle,\qquad
 (\partial_t-\lambda/U)\langle z,P_t r\rangle=\lambda\langle r,P_t r\rangle .
$$
第二式在左端用伴随，第一槽的共轭给出同一个 $\lambda$。两次积分得到精确式
$$
 \mathcal C(t)=U e^{\lambda t/U}
    +\lambda^2\int_0^t s e^{\lambda s/U}\langle r,P_{t-s}r\rangle ds .
$$
共同旋转使 $E[x_0x_t]=\operatorname{Re}\mathcal C(t)$。中心化半群收缩 $e^{-mDt}$，故
$$
 E[x_0x_t]\le U e^{-Dt/U}\cos(|b|t/U)
 +(D^2+b^2)(J-1/U)e^{-mDt} t^2\int_0^1 s e^{-Dt(1/U-m)s}\,ds . \tag{1}
$$
该式没有用高斯动力学代替原场。

## 3. 噪声、截幅与可复算算术

两端独立噪声不改变异时未截幅相关。强凸 Gibbs 与独立高斯读出给 $Y$ 次高斯方差代理 $g=1/m+0.16$。$L=5$ 时
$$
 E(|Y|-L)_+^2\le4\int_0^\infty r e^{-(r+L)^2/(2g)}dr
 \le4(g/L)^2e^{-L^2/(2g)} .
$$
对两端依次截断用 Cauchy，相关差的绝对值至多 $4g^{3/2}e^{-L^2/(4g)}/L$。用 $2\sqrt g\le1+g$ 即可全程只用分数。

[有理数程序](finite_lag.py)把各自的 $U$ 区间分成 128 段，以相位中点 Taylor 多项式和一次 Lipschitz 余量包围余弦。对非负 $x$，$e^{-x}$ 的偶阶 Taylor 截断在上、奇阶在下，由 Lagrange 余项确定。对积分核取最右端的 $U$，再将偶阶上界逐项积分。所有通过判据均用精确分数，浮点数只用于打印已向外取整的数值。[输出记录](finite_lag.txt)可直接复算。

## 4. 将负号转成任意候选的密度下界

单站用 [局部公式 (2)](LOCAL_ZH.md)，$N=1$ 表示只拿一个测试，任何发射条件下都由有界性取 $K=25$，得到 $\sigma_h\ge 2\delta/(25h)$。全场沿用[原证明式 (4)–(5)](../fixed_axis/THREE_FRAMES_ZH.md)的输入耦合，下面显式包围常数。$F=-N^{-1}\sum_i f(Y_{i,0})f(Y_{i,t})$。

记 $G(z)=|z|^2 z$，$\Lambda=-D I+bJ_{\rm rot}$。对差向量 $\eta$ 及中点 $w=z+\eta/2$，
$$
 G(z+\eta)-G(z)=(|w|^2 I+2ww^\top)\eta+|\eta|^2\eta/4 .
$$
首项乘 $\Lambda$ 后对称部分最大特征值为 $(\sqrt{D^2+b^2}-2D)|w|^2$。用 $|w|^2\le 2|z|^2+|\eta|^2/2$，程序核对两组均满足 $2u(\sqrt{D^2+b^2}-2D)_+\le c_0=0.003\le Du/2$。于是整项与 $\eta$ 作内积的上界为 $c_0 |z|^2|\eta|^2$，其中已乘 $u$。线性部分的对角损失 $aD$ 至少为邻项总系数 $c\sqrt{D^2+b^2}$。因此原随机游走列和的二矩至多
$$
 M=E_\mu e^{2t c_0|z_o|^2}\le(1-4t c_0/m)^{-1}.
$$
最后一步用[逐站矩递推](AUDIT_ZH.md) $mM_{2k}\le 2k M_{2k-2}$。输入三类初态、热浴、读出噪声在 $F$ 的平均差中对应的系数分别至多 $5(1+\sqrt M),5\sqrt{2DtM},5\sqrt{2}\sigma$，各另乘 $N^{-1/2}$。第一项包括初始读数和传播到终点的影响。对三项联合 Cauchy，用 $m\ge1$ 与输入运输界得到
$$
 |E_Q F-E_P F|\le \sqrt{C^2 D(Q\Vert P)/N},\qquad
 C^2\le 50[2(1+M)+2DtM+2\sigma^2]\le330 .
$$
于是 $\sigma_h/N\ge\delta^2/(330h)$，得到表中的全场值。这里的 $K=25$ 仅用于单点。全场的任意隐解释都可使用空间相关发射。
