# 第一深负质量点，零模加整个第一壳的体积增长界

固定原 M1，$\beta=-\tau=.15625$，$a=.18\sqrt3$，三维尖球、零外场。写 $L$ 为零模与六个第一壳实坐标合成的正交投影，$B$ 为其 Fourier 标号集合，$x=LX$，$Y=(P-L)X$，$m=E_\mu x$ 为常数场，$y=x-m$。在原稳态有
$$
 \boxed{\qquad \Delta_B\le C\chi_B\le C'\left(1+V^{1/4}
            (P_B^{\rm snap})^{3/4}\right).\qquad}                       \tag{1}
$$
这里 $P_B^{\rm snap}=V E_\mu\|E[y\mid Y]\|^2$，$\chi_B=V E_\mu\|y\|^2$。删掉**整个块**后只给剩余场的一帧。常数对充分大盒统一。这个联合上界仍允许两者一起发散。

主要新增步骤是原场上一个七维随时间转动的真实割线估计。真实热得分的平移方向也随它转动，转动费用的一部分被三次项消去。这样可以在同一时刻、同一空间位置使用热幅，不需要随时间任选的低模控制。

## 1. 压缩割线和分离出的低频部分

下文 $E$ 表示从任意固定完整初态出发的期望。设
$$
 W=X^2-X y+y^2/3=(X-y/2)^2+y^2/12,\qquad M(X)=L W L/6 .
$$
矩阵作用在 $L$ 的值域，乘积为逐点实乘。沿原真实过程，取任意确定初始单位向量 $u_0$，令
$$
 \dot u=-M(X)u,\qquad v=u/\|u\|,\qquad
 \dot v=-\Pi_v L(Wv)/6,\qquad \Pi_v=I-vv^\top .
$$
有限时间内 $u$ 不会为零。$v$ 是规范实三角多项式，故 $\|v\|_\infty\le\sqrt7$，$\|\nabla v\|_\infty+\|Kv\|_\infty\le C/R$。

**长窗结论。** 对充分大的盒和时间 $T$，一致于两种初态，
$$
 E\fint_0^T \int v_t^2 W_t > .96 .                                     \tag{2}
$$
反设有 $T,R\to\infty$ 的违例。去掉首个固定长的时段，只会在此非负量平均的上端增加 $o(1)$。以下尖括号是时间、噪声、空间平均的子列极限，范数已含空间积分。用[单帧证明](FRAME_ZH.md)保证 $z=\langle X^2\rangle\le6.1$，$G=\langle|\nabla X|^2\rangle\le1.08$，$Q=\langle X^4\rangle\le106.75$，$|m|<2.5$。从任意初态经固定烧入后 $Z=\|X\|^2>6.1$ 的概率指数小。$\sqrt Z$ 有一致次高斯上尾，因为只在末段用固定时间流界和 Brownian 浓缩，故该例外事件上任意固定次 $Z$ 矩也指数小。

令 $L_2$ 为 $B+B$ 上的正交投影，$H_2=I-L_2$ 在全部乘积频率上作用。记
$$
 z_v=\langle v^2X^2\rangle,\quad Q_v=\langle v^2X^4\rangle,\quad
 G_v=\langle v^2|\nabla X|^2\rangle,\quad A_v=\langle\|H_2(vX)\|^2\rangle,
 \quad s=\langle v^2 W\rangle-A_v .
$$
因 $vy$ 支持在 $B+B$，有
$$
 s=\langle\|L_2[v(X-y/2)]\|^2+\|vy\|^2/12\rangle\ge0,\qquad
 z_v\le A_v+4s\le .96+3s,\qquad G_v\le7G.                            \tag{3}
$$

## 2. 用补集的能量控制方向选择后的四矩

需要比 $7Q$ 更紧的估计。先用普通终端平移，按[单帧证明](FRAME_ZH.md)第 2 节的 $I$ 但将 $(Z_*,Q_*,G_*)$ 取成真实时间平均 $(z,Q,G)$。固定末窗长度后作长时间平均再送末窗长度趋于无穷，时间平移不改变极限。记 $H=2g_d-\int_* kd^2 I$，$g_d=\int_*kd$，$\int_* f=4\pi\int_0^1 u^2 f(u^2)du$，$k=u^2$。与该文相同的得分场配方和 $z'$ 的长窗平均给
$$
 (1-C_0)Q+162H+C_0 z^2
 \le18(4\pi/3)+18\beta z+18a g_d\langle X\rangle,\qquad C_0=a^2/8.
$$
脚本用 $|\langle X\rangle|\le2.5,\ G\le1.08$ 验证 $Q\le6+5.4z$。以 $7-v^2$ 为非负权作 Cauchy 得
$$
 Q_v\le 7Q-(7z-z_v)^2/6
 \le 42+1.5(5.4)^2+5.4 z_v.                                         \tag{4}
$$
最后一步对 $7z-z_v$ 配方。

## 3. 沿运动方向平移真实噪声

固定长度 $h$ 和终时 $t$，只取已超过烧入期 $h$ 以上的终点。取实规范 Fourier 基 $e_i$，波矢满足 $3/R<|p_i|<1-1/R$，$k_i=|p_i|^2$。这样 $v_r e_i$ 始终在原球内，且 $e_i$ 在 $B+B$ 外。每个径向壳取固定 $\omega>\beta,d>0$。在 $t-h\le r\le t$ 令
$$
 \theta(r)=e^{-\omega(t-r)}\min(1,r-t+h),\quad
 h_i(r)=\theta(r)v_r e_i,\qquad
 \xi_i=\sqrt{V/2}\int_{t-h}^{t}
      [\dot h_i-Db(X_r) h_i]\cdot dW_r .
$$
这是适应积分，$v_r$ 没有直接鞅项。原线性变分在上述控制下的响应恰为 $h_i(r)$。对 $F_i=\langle v_t X_t,e_i\rangle_{\rm space}$，Brownian 积分分部给
$$
 E[\xi_i F_i]=E\int v_t^2 e_i^2+
              E\langle\delta_i v_t,L(X_t e_i)\rangle_{\rm space}.      \tag{5}
$$
$\delta_i v_t$ 是在 $X_r$ 沿 $h_i(r)$ 扰动下的方向变分，窗起点的变分为零。这里必须保留第二项，方向与热噪声不独立。

对固定 $h$，$\sup_i E\|\delta_i v_t\|^2\le C_h$。确实方向方程对方向的导数范数至多 $C(1+Z_r)$，场扰动源至多 $C(1+\sqrt{Z_r})$，因为 $v,h_i$ 及 $Lh_i$ 的空间上确界一致有界。Gronwall、Jensen 和烧入后的 $Z_r$ 指数矩给此界。每个固定指数的矩对充分大盒有界，所需盒长可依赖 $h$。有限盒积分分部可先对初态给定后的路径局部化，原场一阶流有统一有限时间上界，方向变分由同一 Gronwall 控制，故局部化可去掉。按 $i$ 求和，用 Parseval，
$$
 \sum_i E\|L(X_t e_i)\|^2\le 7 E Z_t .
$$
故 (5) 第二项乘 $d_i/V$ 后求和为 $O_h(V^{-1/2})$。首项按完整壳求和恰给壳模数，因为 $\int v_t^2=1$。

计算 $E\xi_i^2/V$。去掉整体正交投影只增大平方。除去起始一单位的截断项和统一 $O(1/R)$ 的空间导数误差，积分核在去掉 $\theta$ 后是
$$
 [(\omega+9k_i-\beta)v+\dot v+X^2v/6] e_i
                  -2a v\nabla X\cdot\nabla e_i .
$$
误差来自 $Kv,\nabla v$，平均平方为 $O(1/R^2)$，交叉项由四矩及 $E Z^2\le E\int X^4$ 支付。起始截断在 $h\to\infty$ 后消失。完整半径壳的 $\sum e_i\nabla e_i=0$，$\sum\nabla e_i\otimes\nabla e_i$ 为壳模数乘 $k_i I/3$。先取长窗与大盒极限，再送 $h\to\infty$。时间平均可平移固定长度，且 $\langle v,\dot v\rangle_{\rm space}=0$。得每个径向壳的费用上包，按非负壳权积分理解，
$$
 I_v(k)=\frac{(\omega+9k-\beta)^2+
      (\omega+9k-\beta)z_v/3+(Q_v+J_v)/36+4a^2 kG_v/3}{4\omega},
$$
$$
 J_v=\langle36\|\dot v\|^2+12\langle X^2v,\dot v\rangle_{\rm space}\rangle .
$$
对 $F_i-d_i \xi_i/V$ 配方并用 (5)，丢掉的边缘频带相对体积趋零。由 $\sum_i F_i^2\le\|H_2(v_t X_t)\|^2$ 得
$$
                 A_v\ge\int_* (2d-d^2 I_v).                           \tag{6}
$$

## 4. 方向转动的真实符号

代入方向方程，得到精确消去
$$
 J_v=\left\langle
   \|\Pi_v L[(X^2-W)v]\|^2-\|\Pi_v L(X^2 v)\|^2
 \right\rangle .
$$
第一项中 $X^2-W=y(X-y/3)$。因 $y$ 只在 $B$ 上有谱，$L(y f)=L(y L_2 f)$。故
$$
 J_v\le\left\langle \|y\|_\infty^2\|L_2[v(X-y/3)]\|^2\right\rangle
 \le 175\,(4/3)s .
$$
第二步在 $Z\le6.1$ 上用 $\|y\|_\infty^2\le14(Z+m^2)<175$，补集按第 1 节可忽略。因 $X-y/3=(X-y/2)+y/6$，配方系数是 $1+12/36=4/3$。

由 (3)–(4)，$Q_v+J_v\le95+252s$。在 (6) 中用 $z_v\le.96+3s$ 和 $G_v\le7.56$，脚本核验
$$
             A_v>.99-.38s .
$$
这与 $A_v+s\le.96$ 矛盾，证得 (2)。[有理核验](check_seven.py)沿用[单帧证明](FRAME_ZH.md)每壳选权法，梯度项和运动方向项的选权参考三元组分别为 $(3,20,.5)$ 和 $(1,100,7.56)$，$\omega,d$ 均向下截到八位。两种壳权只用于各自的分部。

## 5. 从长窗到七维矩阵权

取固定、充分长的时长 $T_0$。先烧入 1 单位使 $Z\le M_0$，失败概率一致指数小，$M_0$ 充分大，这只用正时间二矩和固定时间浓缩。再从给定状态、给定方向运行 $T_0$。对 $\|X_0\|^2\le M_0$，路径范数 $(\int_0^{T_0} Z_r dr)^{1/2}$ 的均值一致有界，由二次能量的微分上界得到；它关于 Brownian 的 Cameron–Martin Lipschitz 常数至多 $C_{T_0}/\sqrt V$，由原流共同度量界。故其超过充分大固定值的概率指数小。

在该路径球内，方向方程的 Gronwall 估计给
$$
 \|v-\widetilde v\|_{L^\infty_t}
 \le C_{T_0}\|X-\widetilde X\|_{L^2_t L^2_{\rm space}} .
$$
这里两条方向的起点相同，用了
$\|M(X)-M(\widetilde X)\|\le C(1+\|X\|+\|\widetilde X\|)\|X-\widetilde X\|$。
故 (2) 左侧的被平均随机量 $\fint_0^{T_0}\int v_t^2 W_t$ 在路径球上有界且 Lipschitz，适用同一浓缩。严格说可先按场路径二范数作球投影再应用浓缩；被截掉的期望由路径范数尾界控制。结合 (2)，该量低于 .95 的概率至多 $Ce^{-cV}$。对烧入前的状态无约束。

令 $U_t$ 为第 1 节从时刻 0 开始的矩阵传播子，$T=T_0+1$。$\|U_t\|\le1$ 且每个确定单位方向满足
$\|U_t u_0\|^2=\exp(-\int_0^t\int v_r^2 W_r\,dr/3)$。因 $.95>6\beta$，在充分大的固定 $T_0$、再充分大的盒上，
$$
 e^{2\beta T}E_X U_T^\top U_T\preceq I/2
$$
对全部初态成立。定义
$$
 H(X)=I/4+\int_0^T e^{2\beta t} E_X U_t^\top U_t\,dt .
$$
由 Markov 性和传播子复合，对全场生成元 $\mathcal L$ 有
$$
 H\succeq I/4,\quad \|H\|+\|\partial H\|\le C,\qquad
 \mathcal L H+2\beta H-MH-HM\preceq-I/3 .                          \tag{7}
$$
实际右端为 $e^{2\beta T}E_X U_T^\top U_T-I+(\beta I-M)/2$。一阶导数界由原场流导数和 $\|\partial M\|\le C(1+\|X\|)$、传播子收缩及
$\sup_X E_X\int_0^T(1+\|X_r\|)\,dr<\infty$ 得到，最后用正时间二矩 $C(1+r^{-1})$。固定盒可在初态紧集上对流和 $U_t$ 再求一次导数，二阶源为原漂移二阶导数与有限时一次变分的乘积及 $\partial M,\partial^2 M$ 的相应项，至多有多项式矩增长，故可用停时 Itô 或直接从半群复合求 (7)。

## 6. 对真实稳态方差的作用

以下用 $S^2=E_\mu\|y\|^2,\ p^2=E_\mu\|E[y\mid Y]\|^2,\ F=L b(m+Y)$。精确展开
$$
 L b(X)= F+(\beta I-M)y+\mathcal R,\qquad
 \|\mathcal R\|\le C R^{-1}(1+\sqrt Z)\|y\|.
$$
余项含 $-9Ky$ 及主动梯度差，由低模的 $1/R$ 梯度因子直接得到。对 $y^\top H(X)y$ 应用真实稳态方程，噪声二阶项和混合导数项的期望为 $O(D)$，只对七个方向求和。由 (7) 和 $Z$ 尾界，
$$
 S^2/3\le 2E_\mu y^\top H(X) F + C S^2/R+C D .
$$
将 $H$ 换成 $H(m+Y)$ 的误差至多 $C E_\mu\|y\|^2\|F\|$。按[大幅反馈证明](../analysis/PATCH_ZH.md)的整块式 (1)，误差可取至多 $\epsilon S^2+C_\epsilon(pS+D)$。对剩余项给定 $Y$ 后用 Cauchy，再取足够小的固定 $\epsilon$，得到
$$
 S^2\le C(p\|F\|_{L^2(\mu)}+p S+D).
$$
由[交叉稳态界](../gradient/GAMMA_ZH.md)的 $E_\mu\|F\|^2\le C(S^2+p)$，Young 不等式给 $S^2\le C(p^{3/2}+D)$。乘以 $V$，再由[双帧增量](../../collective_0101/analysis/RAW_ZH.md)及 $\chi_B$ 的热下界，得 (1)。

本篇的运动方向热幅证书使用了 $\beta=.15625$。第二个深点 $.234$ 的七维结论不能由这些数字直接推出。
