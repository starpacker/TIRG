# 两深点的正负频配对及任一高频窄带的体积界

原三维 M1，零外场、$a=.18\sqrt3$、$V=R^3$、$D=1/V$，只删零模 $q$，$Y=X-q$，$m=E_\mu q$，$y=q-m$。保持物理时钟和原尖球。写
$$
 \chi=VEy^2,\quad P_*=V E|E[y\mid Y]|^2,\qquad
 V E[y_t y_0]=\int_{\mathbb R} e^{i\omega t}\,d\sigma_V(\omega).
$$
$\sigma_V$ 为真实双边时间谱，质量 $\chi$。以下同时适用于 $\beta=.15625,.234$，常数不依赖盒子。

**定理。** 对任意固定 $0<d_1<d_2$，存在 $\Omega_0,C$ 使得所有充分大盒和所有 $\Omega\ge\Omega_0$ 上，
$$
 \boxed{\quad
 \chi\le C\big[1+\Omega P_*+\Omega\,\sigma_V\{d_1\Omega<|\omega|<d_2\Omega\}\big],
 \qquad
 \Omega\,\sigma_V\{d_1\Omega<|\omega|<d_2\Omega\}\le C(\chi+\Omega P_*).
 \quad}                                                               \tag{1}
$$
频带可事先指定任意小的相对宽度。各式允许 $\Omega$ 随体积变动。特别是只要选定一个这样的固定物理频带，常数 1、单帧预测量、该频带质量三者之和便与 $\chi$ 双向可比。反向用 $P_*\le\chi$、谱总质量 $\chi$ 及热下界 $\chi\ge c$。相比[固定平滑核](../hidden/BAND_ZH.md)，此处可以删掉指定带外的**全部**频率。

还有一个不用带宽常数的主阶系数。记
$$
 \lambda=\|Y\|^2/6-\beta+(q^2+qm+m^2)/18,\qquad
 K_*=V E[\lambda y^2] .
$$
有 $c\chi-C(1+P_*)\le K_*\le C\chi$。对任意实偶光滑函数 $\phi$，紧支撑且在零点附近为零，所有 $\Omega\ge1$，
$$
 \boxed{\quad
 \left|\Omega\int\phi(\omega/\Omega)\,d\sigma_V
       -\frac{K_*}{\pi}\int\frac{\phi(z)}{z^2}\,dz\right|
 \le C_\phi\big(\Omega P_*+\sqrt{\Omega P_*\chi}+\chi/\sqrt\Omega\big).
 \quad}                                                               \tag{2}
$$
若 $\chi\to\infty$，$\Omega\to\infty$ 且 $\Omega P_*=o(\chi)$，除以 $K_*$ 后右端趋零。此时用光滑函数从上下逼近频带指示函数，可得
$$
 \frac{\Omega\,\sigma_V\{d_1\Omega<|\omega|<d_2\Omega\}}{K_*}
 \longrightarrow\frac2\pi(1/d_1-1/d_2).
$$
这是原有限盒谱的联合极限，未把它解释为每个固定盒的无穷频率尾部。

## 1. 积分半群的等时配对

设 $P_t$ 为真转移半群，$s^2=Ey^2$，$p^2=E|E[y\mid Y]|^2$。记
$$
 M(t)=\tfrac V2 E(q_t-q_0)^2=\int(1-\cos(\omega t))\,d\sigma_V,
 \qquad A_t(Y)=P_t q(m+Y)-m .
$$
用[真实时间位移式 (2)](../analysis/SPEED_ZH.md)的常量比较起点 $m$，对 $0<t\le1$，
$$
 P_tq(X)-q=A_t(Y)-t\lambda y+R_t,\qquad
 \|R_t\|_{L^2(\mu)}\le Ct^{3/2}s .
$$
这里及以下指数尾误差由 $s^2\ge c/V$ 支付。原势能尾及固定低模基有界给 $\|\lambda y\|_2\le Cs$。故由条件 Jensen，
$$
 \|A_t\|_{L^2(\mu)}\le C(\sqrt{M(t)/V}+t s).
$$
与 $y$ 配对，$A_t$ 的贡献只取决于条件均值。由平稳性，
$$
 |M(t)-tK_*|\le C[\sqrt{P_* M(t)}+t\sqrt{P_*\chi}+t^{3/2}\chi] .
$$
已知 $|K_*|\le C\chi$，吸收含 $\sqrt{M(t)}$ 的项再代回，得到
$$
 M(t)\le C(P_*+t\chi),\qquad
 |M(t)-tK_*|\le C[P_*+\sqrt{P_* t\chi}+t^{3/2}\chi] .                \tag{3}
$$

## 2. 用一次固定短窗证明 $K_*$ 的下界

使用[真实割线权式 (7)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/SECANT_ZH.md)的函数 $w$。置 $\ell=(q^2+4\|Y\|^2)/24-\beta\le\lambda$，则
$$
 1/4\le w\le C,\quad \|\partial w\|\le C,\quad
 \mathcal Lw\le 2\ell w-1/3,\quad |\mathcal L w|\le C(1+\|X\|^2).
$$
末式来自同一生成元等式中有界的固定时长指数矩。以下 $Q=\int X^4$。由[位移证明第 1 节](../analysis/SPEED_ZH.md)的给定起点矩界，
$E_z\|X_r-z\|^2\le Cr(1+Q(z))$，$E_z Q(X_r)\le C(1+Q(z))$。故
$$
 P_t w(z)-w(z)\le t(2\ell(z)w(z)-1/3)+Ct^{3/2}(1+Q(z))^k ,
$$
其中 $k$ 固定。确实将 $2\ell w$ 的期望换成起点值时用二次差、$w$ 的 Lipschitz 界和 Cauchy。另由 Itô 公式与 $D\|\partial w\|^2\le CD$，
$$
 E[y_0^2 |w(X_t)-w(X_0)|^2]\le C(t^2+Dt)s^2 .
$$
两式中乘 $y^2$ 后的多项式权均可由固定势能球和指数尾处理。

令 $d_t=q_t-q_0$。对平稳量 $w(X_t)y_t^2$ 直接相减，
$$
 E[w(X_t)d_t^2]=E[y_0^2(w(X_0)-w(X_t))]-2E[w(X_t)y_0d_t] .            \tag{4}
$$
右侧末项把 $w(X_t)$ 换成 $w(X_0)$，乘 $V$ 后误差至多
$C(t+\sqrt{Dt})\sqrt{\chi M(t)}$。对剩余项取条件期望，代入第 1 节的展开，$2t\lambda w y^2$ 足以支付 $2t\ell w y^2$。故
$$
 \begin{aligned}
 C M(t)\ge{}&t\chi/3-2V|E[w(X)y A_t(Y)]|\\
 &- C t^{3/2}\chi-C(t+\sqrt{Dt})\sqrt{\chi M(t)} .
 \end{aligned}                                                       \tag{5}
$$
不能直接对含 $w(X)$ 的项使用条件中心化。先换成 $w(m+Y)$，留下至多 $C V E[y^2|A_t|]$ 的代价。由同一给定起点矩界及三次差，
$$
 |A_t(Y)-t F(Y)|\le C t^{3/2}(1+Q(X))^k,\qquad F(Y)=b_q(m+Y).
$$
用[真实场斑块估计式 (1)](../analysis/PATCH_ZH.md)，对任意固定 $\eta>0$，
$$
 V |E[w(X)y A_t(Y)]|
 \le C\sqrt{P_* M(t)}+\eta t\chi+
          C_\eta t(1+\sqrt{P_*\chi})+Ct^{3/2}\chi .
$$
代回 (5)，用 Young 将 $C(t+\sqrt{Dt})\sqrt{\chi M(t)}$ 放宽成 $M(t)+C(t^2+Dt)\chi$，将 $\sqrt{P_* M(t)}$ 放宽成 $M(t)+C P_*$。先选 $\eta$ 足够小，再令 $t$ 及 $D$ 充分小，得到常数 $c_0>0$ 使
$$
 M(t)\ge c_0 t\chi-C(t+P_*) .
$$
在 (3) 里选一个充分小而固定的 $t$，吸收 $Ct^{3/2}\chi$ 和几何均值，便得 $K_*\ge c\chi-C(1+P_*)$。整段没有对 $F$ 作时间大导数插值。

## 3. 窄带配对

令 $\check\phi(u)=(2\pi)^{-1}\int e^{-iuz}\phi(z)dz$。利用 $\phi(0)=0$ 与正负时间配对，
$$
 \int\phi(\omega/\Omega)\,d\sigma_V
             =-\int_{\mathbb R}\check\phi(u) M(|u|/\Omega)du .
$$
有 $-\int |u|\check\phi(u)du=\pi^{-1}\int \phi(z)/z^2 dz$。可先乘 $e^{-\epsilon|u|}$，积分 $|u| e^{-\epsilon|u|}\cos(uz)$ 得 $2(\epsilon^2-z^2)/(\epsilon^2+z^2)^2$，再用支撑离零取极限。(3) 的误差式对 $t>1$ 也成立，因为 $M(t)\le2\chi$。代入并用 $\check\phi$ 的快速衰减即得 (2)。

取 $0\le\phi\le1$ 非零且支撑紧含于所给频带的单位缩放版，代入 $K_*$ 下界。先选 $\Omega_0$ 使 $C_\phi/\sqrt\Omega$ 足够小，再用 Young 吸收 $C_\phi\sqrt{\Omega P_*\chi}$。这证明 (1) 的第一式。用非负偶光滑函数从上方覆盖该带，得到第二式。

**范围。** 该结论对指定频带的真实谱质量给出了双侧不等式。它仍允许 $\sigma_V$ 在每个固定高带上都有增长，因而未推出 $\chi\le C(1+P_*)$，也未决定临界点存在性。[核验脚本](check_annulus.py)检验正负频系数、稳态乘积和割线代数。

## 4. 七维块与第二点的共轭对

(1)、(2) 还适用于 $\beta=.15625$ 的零模加第一壳整个实块，以及 $\beta=.234$ 时单独删除任一第一壳共轭对。记 $x=LX,m=Ex,y=x-m,Y=X-x$，$\sigma_V$ 换成所有块内实坐标时间谱的和。令
$$
 J(X)=-\int_0^1 L Db(m+Y+\theta y)L\,d\theta,\qquad
 K_*=V E\langle y,J(X)y\rangle .
$$
这里 $J$ 是完整低块割线，允许非对称部分。对 $J_0=L(X^2-Xy+y^2/3)L/6-\beta I$，有 $\|J-J_0\|\le C R^{-1}(1+\|X\|)$。取[七维矩阵权式 (7)](../phases/SEVEN_ZH.md)或[共轭对第 5 节](../phases/PAIR_FRAME_ZH.md)的 $W$，满足
$$
 I/4\preceq W\preceq C I,\qquad
 \|\partial W\|\le C,\quad
 \mathcal L W\preceq J_0 W+W J_0-I/3,\quad
 \|\mathcal L W\|\le C(1+\|X\|^2).
$$

[整块短窗证明](../analysis/BLOCK_SPEED_ZH.md)第 1 节给出
$$
 P_t x(X)-x=A_t(Y)-t J(X)y+R_t,\qquad
 A_t(Y)=P_t x(m+Y)-m,\qquad
 \|R_t\|_{L^2(\mu)}\le C t^{3/2}s ,
$$
其中 $s^2=E\|y\|^2$。此处保留完整 $J$ 故无 $t/R$ 项。具体地，对任一低块单位方向 $e$，从线段上的 $z$ 出发，
$E_z\|\partial_z X_r e-e\|^2\le C r^2(1+Q(z))$，而
$\|L[Db(X_r)-Db(z)]e\|\le C(1+\|X_r\|+\|z\|)\|X_r-z\|$，因此 $E_z LDb(X_r)\partial_z X_r e-L Db(z)$ 只需 $O(\sqrt r)(1+Q(z))^k$。沿线段和时间积分即得。第 1 节按实内积直接成立。

第 2 节用 $W$ 替代 $w$，将 (4) 的三项依次写成
$E d_t^\top W_t d_t$、$E y_0^\top(W_0-W_t)y_0$ 和 $-2 E y_0^\top W_t d_t$。对 $\mathcal L W$ 的矩阵上界计算给定起点后的时间积分，$J_0W+WJ_0$ 的差由 $W$ 的 Lipschitz 界与 $J_0$ 的二次差控制。在起点换成 $J^\top W+WJ$ 的误差乘 $V$ 后至多 $Ct\chi/R$，在 (5) 中吸收。其余估计只用固定矩阵维数和[整块斑块界](../analysis/PATCH_ZH.md)，所以 $K_*$ 的下界与频带配对仍成立。

在第二点将四块的不等式相加，也得到整个七维实块的频带式 (1)，但 $P_*$ 必须用单删零模、三个共轭对分别删除的预测方差之和。它一般大于七个坐标同时删除的预测方差。

## 5. 可以消除时间余项的平方根损失

事实上 (2) 最后一项 $\chi/\sqrt\Omega$ 可换为 $\chi/\Omega$。这是因为在[向量场瞬时上界](SECOND_ZH.md)第 1 节的良态 $\|b(X)\|\le M_0$ 上，低块线段 $z=X-\theta y$ 满足 $\|b(z)\|\le C$，见[交叉估计式 (3)](GAMMA_ZH.md)。从这些确定起点出发，第 2 节的漂移矩估计给 $\sup_{r\le1}E_z\|b(X_r)\|^2\le C$。对每个低块单位 $e$，
$$
 E_z\|\partial_z X_r e-e\|^2\le C r^2,\qquad
 \|E_z L[Db(X_r)-Db(z)]e\|\le Cr .
$$
第二式的线性场差用 $\|E_z(X_r-z)\|\le Cr$，二次余项用 $E_z\|X_r-z\|^2\le Cr$。只和有界的低模基及其梯度配对。故 $E_z LDb(X_r)\partial_z X_r e-LDb(z)e$ 为 $O(r)$。坏态上仍用前述 $O(\sqrt r)$ 界，但也可用相同的 $O(r)$ 界乘 $C(1+\|b(X)\|+Q(X))^k$，因为漂移矩估计对一般初态只多固定幂次的 $W(z)$。坏态概率至多 $C e^{-c V^{4\delta}}$，其任意所需固定阶矩由[漂移矩界](SPATIAL_ZH.md)控制。因 $s^2\ge c/V$，第 1 节和第 4 节的 $R_t$ 一致改进为 $\|R_t\|_2\le Ct^2 s$。重新计算 (3) 和第 3 节的 Fourier 配对即得声称的改进，第 2 节的严格正下界无须修改。

另有一个保留时间方向的式子，可完全消掉快照项。令 $h=x-E[x\mid Y]$，$H=V E\|h\|^2$，从同一个 $Y$ 条件独立抽取两份 $x,x'$，相应 $X=x+Y,X'=x'+Y$。置
$$
 K_h=-\tfrac V2 E\langle x-x', L(b(X)-b(X'))\rangle .
$$
对两份初态间的线段作同一估计，这次的二范数误差是 $Ct^2\sqrt{H/V}$，因为两边缘都是真稳态且由[热平移下界](../../collective_0101/analysis/OBSERVER_ZH.md)有 $H\ge c$。按条件独立配对，
$$
 V E\langle h_0,x_t-x_0\rangle=-tK_h+O(t^2 H) .
$$
于是对第 3 节的同一核，
$$
 \left|\Omega V\int_{\mathbb R}\check\phi(u) E\langle h_0,x_{|u|/\Omega}\rangle du
             -\frac{K_h}{\pi}\int\frac{\phi(z)}{z^2}dz\right|
      \le C_\phi H/\Omega+C_{\phi,N}\sqrt{H\chi}\,\Omega^{-N}.
$$
最后一项来自 $|u|>\Omega$，用了 $|K_h|\le C H$ 与平稳 Cauchy。这个折叠核只取未来方向，不能把它当作 $h,x$ 的对称交叉谱。上述正负频配对对自相关能成立，是因为实标量平稳自相关为偶函数。
