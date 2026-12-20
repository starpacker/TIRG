# 曝光三角区域上的有符号核

原连续三维主动稳态五帧的全部传播可改用至多三格的正向切向流与标量传播。消去公共时间项后，所得 $|F|<57.311$，$|K(0,0)-F|<57.420$。这里 $F=E O_\Sigma/h^2$，$h=.004$。这改进了[原中帧界](../MIDPOINT.md)的 $241.953$，但距离判号所需的尺度仍很远。结论保留[归档六阶运输半径](../review/REVIEW.md)的抽样和数值前提。

## 二形式的精确重组

沿用[中帧记号](../MIDPOINT.md)，$f=(a,d,ad,d^2)$，$g_{ij}$ 定义为 $\Omega(z,y)=\sum g_{ij}z_i y_j$。其中 $d=X_{-b}$，场空间外导数写作 $\mathrm d$。设 $P$ 为原正向半群。用无量纲时间定义

$$
 T(q,s,r)=\sum_{ij}P_{qh}(g_{ij}P_{sh}Lf_j)\,\mathrm dP_{rh}f_i,\qquad
 C(q,s,r)=\sum_{ij}P_{qh}(g_{ij}P_{sh}Lf_j)\,\mathrm dP_{rh}Lf_i .
$$

这里及下文的 $T,C$ 是一形式。$T_r=hC$。取外导数时把乘号换成两个因子导数的楔积，如

$$
 \mathrm dT=\sum_{ij}\mathrm dP_{qh}(g_{ij}P_{sh}Lf_j)\wedge\mathrm dP_{rh}f_i .
$$

[全传播恒等式](../current/PROOF.md)的 $\alpha_h,\alpha_*$ 在模去恰当微分后满足

$$
 \alpha_h \equiv \frac13\sum_{u,v=1}^3\frac{W_{uv}}{uv}
      \int_0^u\int_0^v T(q,s,u-q)\,ds\,dq,\qquad
 \alpha_* \equiv T(0,0,0)/3. \tag{1}
$$

证明可直接用原三时词。早中晚值分别下标 $-,0,+$，原楔积读出是 $-\sum g_{ij}(f_{i,-}-f_{i,0})(f_{j,+}-f_{j,0})/6$。第一插入积分中的 $p\,\mathrm dz$ 可换成 $-z\,\mathrm dp$，差为恰当微分。第二积分在交换 $u,v$ 和 $i,j$ 后给相同贡献，因为 $W$ 对称且 $g$ 反对称。当早端为空时第一积分是恰当微分，当晚端为空时第二积分为零。合并中帧减项，用 $(P_{vh}-I)f_j=h\int_0^v P_{sh}Lf_j\,ds$，即得 (1)。所以等式同时适用于 $\mu(v_{\rm cur}\cdot\alpha)$ 和外导数本身。三时词的正则性和交换积分沿用[全传播证明](../current/PROOF.md)第一节。

对 $i-1<q<i,j-1<s<j$ 定义 $K(q,s)=\sum_{u\ge i,v\ge j}W_{uv}/(uv)$，范围外取零。下文核 $K$ 与原点曲率 $K(0,0)$ 以记号区分。

$$
 K=\frac1{12}\begin{pmatrix}35&-17&4\\-17&3&0\\4&0&0\end{pmatrix}.
$$

三角积分区域给出

$$
 3\,\mathrm d(\alpha_h-\alpha_*) =
 \iint K(q,s)\,\mathrm d[T(q,s,0)-T(0,0,0)]\,dqds
 +h\iiint K(q+r,s)\,\mathrm d C(q,s,r)\,dqdsdr . \tag{2}
$$

所有时长非负。二元核的总质量为 1，非零总次数至 2 的矩均为零。这来自把单项 $q^a s^b$ 在每格精确积分。三元核的 $q^a r^b s^c$ 矩是二元核的 $q^{a+b+1}s^c$ 矩乘 $a!b!/(a+b+1)!$，所以常数和一次项全部消去。这里是联合带符号的精确抵消，不预设高阶导数小。以 $q^3$ 为例，二元核的积分是 1，更高次的一般项仍在。

为定量上界，把 $T(q,s,0)$ 换成 $T(q,s,\lceil q\rceil-q)$，第二积分只保留 $q+r\ge\lceil q\rceil$。被移去区域恰有 $K(q+r,s)=K(q,s)$，可用 $T_r=hC$ 原样吸收。这一换点同样适用于 (1) 的一形式。两部分的总变差由格子计数分别给出

$$
 \sum |K_{ij}|=20/3,\qquad \sum (i-1)|K_{ij}|=7/3,
$$

其中 $i,j$ 从 1 起。换点前第二项总变差是 $17/3$。任一非零项有 $r\le3,\ q+r+s\le4$。收费选用换点后的一形式。取绝对值的这步仍损失了 (2) 中的部分抵消。

## 短时切向与方向漂移

下文 $\|\cdot\|_p$ 是平稳总体范数。令 $A=\|\nabla_{\rm space}X\|^2,\ U=\int X^4,\ R=\|X\|^2$，$J_t$ 为真实流 Jacobian。[切向估计](../current/PROOF.md)和 [154](../../research154/proof.md) 给出
$\|J_t\|_{\rm op}\le\exp[-t+\zeta\int_0^t A_s ds]$，
$\zeta=.02^2(35512/455)/4$，
$\log E e^{.2A}\le51.964$。
当 $t\le3h$ 时，$2048\zeta t<.2$，先对时间用 Jensen 再用对数凸性，得

$$
 \|\|J_t\|_{\rm op}\|_{2048}
 \le \exp[3h(\zeta\,51.964/.2-1)]<1.012411 .
$$

取 $Y=J_{rh}v_{\rm cur}(X_0)$，以 $1/p=\rho$ 记指数。由 [159](../../research159/proof.md) 和 [200](../../research200/proof.md) 的稳态流矩，$w=\rho-1/2048\in[1/4,1/2]$ 时，

$$
 \|\,\|Y\|\,\|_{p}\le V_\rho =
 M_{2048}\,1.631^{2w-1/2}\,10500^{1/2-w}.
$$

三维旋转立方群下 $Y$ 等变。取 $n_a=6,n_d=12$。因实场共轭成对，在每个壳上把非负平方和的 $p/2$ 次幂下界为各项的 $p/2$ 次幂之和，得
$\sum_i (n_i/2)2^{p/2}\|Y_i\|_p^p\le V_\rho^p$。
所以对非负 $x_a,x_d$ 可同时付费

$$
 x_a\|Y_a\|_p+x_d\|Y_d\|_p
 \le D_\rho(x_a,x_d)=
 \frac{V_\rho}{\sqrt2}
 \left(\sum_{i=a,d}[x_i(2/n_i)^\rho]^{1/(1-\rho)}\right)^{1-\rho}.
$$

取 $b_i=\|X_i\|_6$ 的[原上端](../MIDPOINT.md)，同一耦合由四次高斯矩与 $W_6$ 给 $R_2=\|R\|_2<6.275$。令 $A_i=\|B_i\|_4$，$\kappa_i=1+k_i$，$k_a=9,k_d=18$。在实正交二维块上对 $|B_i|^2\mathbf B/2$ 作得分分部，方向 $e=\mathbf B/\|\mathbf B\|$，Jacobian 块为 $M$。所得导数乘子为 $-(\operatorname{tr} M+2e^T M e)/2$。用[原二维漂移块](../MIDPOINT.md)及 $|X_{2i}|\le\sqrt{R/2}$，得

$$
 A_i^2\le A_i(10500/(2n_i))^{1/4}
          +2\kappa_i+1.5R_2+.08k_i\sqrt{R_2/2}.
$$

因此 $A_a<8.891,\ A_d<9.716$。另对任意实场 $Y$，
$$
 |(\nabla B_i)Y|\le \kappa_i |Y_i|+H\|Y\|,\qquad H=\sqrt U/2+.36\sqrt A ,
$$
由对单个 Fourier 输出作 Cauchy 及 $\|\nabla_{\rm space}Y\|\le9\|Y\|$ 得到。控制 $\|H\|_{64}$ 无需更高阶运输半径。由 [157](../../research157/proof.md)，$\theta=.012,\beta=.645-16\theta,\ u_0=1476/\beta$ 时
$$
 E[e^{\theta U}\sqrt U(\beta U-1476)\mathbf1_{U>u_0}]
 \le1476\sqrt{u_0}e^{\theta u_0}.
$$
在 $U>L=3600$，$U^{31.5}e^{-\theta U}/(\beta U-1476)$ 递减。因此
$$
 E U^{32}\le L^{32}\left(1+
 \frac{1476\sqrt{u_0/L}\,e^{\theta(u_0-L)}}{\beta L-1476}\right).
$$
同理 $E A^{32}\le270^{32}(1+e^{51.964-.2\cdot270})$。合计 $\|H\|_{64}<35.993$。

## 合并同一时刻上的项

从同一稳态初点取两支条件独立的真实扩散，仅用于表达半群乘积。第一支到 $rh$，终值记撇。第二支在 $qh$ 取中帧值无撇，在 $(q+s)h$ 取双撇。$Y$ 用第一支的 Jacobian。定义

$$
 \mathcal U(Z)=c\,[Z_a(3d+2d''+d')B_d''
       -Z_d(3d+d''+2d')B_a''
       +Z_d(a'-a'')B_d''] .
$$

直接展开 (1)，$\mu(v_{\rm cur}\cdot T)=E \mathcal U(Y)$。对 $C$ 有

$$
 \mu(v_{\rm cur}\cdot C)=E\left[
 \mathcal U((\nabla B)'Y)+
 c\{(Y_a B_d'+Y_d B_a')B_d''-2Y_d B_d' B_a''\}\right].
$$

这里 $L(ad)=aB_d+dB_a,\ L(d^2)=2dB_d$，因无相反腿。保留差 $a'-a''$，用[时间双向鞅](../MIDPOINT.md)与 $r+q+s\le4$，得
$$
 \|a'-a''\|_6\le I(r)+I(q+s)\le 2I(2)=:\delta,\quad
 I(m)=6^{1/6}\sqrt{2hm}+hm(170000000/24)^{1/6}.
$$
只使用每支的稳态增量上界及凹性。置 $\rho=5/12$，$x_a=6b_d A_d$，$x_d=6b_d A_a+\delta A_d$。计入预因子 $1/3$ 后两部分的单点价格为

$$
 P_T=\frac{b_c}{3} D_\rho(x_a,x_d),\qquad
 P_C=\frac{b_c}{3}\left[
 D_\rho(10x_a,19x_d)
 +\|H\|_{64}V_{\rho-1/64}(x_a+x_d)
 +D_{1/3}(A_d^2,3A_a A_d)\right].
$$

第一式的 Hölder 倒指数为 $(1/6,1/6,1/4,5/12)$，第二式的中项从 $5/12$ 分出 $1/64$，末项用 $(1/6,1/4,1/4,1/3)$。于是

$$
 |F|\le\frac{20}3P_T+\frac{7h}3 P_C
 \le 46.464516+10.845666 <57.311 .
$$

原点曲率三腿的绝对值由 $.72 b_a b_d b_c$ 上包，第三腿 $a-b$ 与 $a$ 同壳。取未显示舍入值合计得 $|K(0,0)-F|<57.420$。没有做有限时间截断、初态替换或数值时间步离散，未使用额外抽样。这个绝对上端不能证明真实传播损失大，也不能代替对 (2) 的有符号积分。

在仓库根运行 `python -B -X utf8 goal03_dynamic/local/local.py`。程序读取原半径，精确核验低阶矩。另对总次数不超过六的 84 个三元单项式逐一比较原段积分、三角积分、换点后的积分，结果完全一致。各项[上端](local.json)以 45 位区间计算。
