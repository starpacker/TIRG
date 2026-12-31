# 联合耗散与连续权重下的原模型判定

**结论**　在原三维 M1 中保持外场为零、固定物理驱动 $a=.18\sqrt3$、原尖球、原噪声和原非线性项。对所有 $R\ge10^6$，
$$
 \boxed{0\le\beta=-\tau\le1/800
 \quad\Longrightarrow\quad C(R,\beta)<1000,\quad
 V\operatorname{Var}_\mu(X_i)<2000.}
$$
$X_i$ 为任意规范实 Fourier 坐标，包含零模，方差围绕本盒真均值。$C$ 是[有限盒最优熵常数](../moving_static/CONTINUE_ZH.md)。因此该区间内中心化二范数弛豫率至少 $1/2000$，并有[长波联合极限](WHITE_ZH.md)。更深的 $\beta=.15625,.234$ 不在所证区间内。

沿用[延迟选点](../moving_coercivity/DELAY_ZH.md)的时间与概率空间，引用其中的式号 (A)–(F)，数字式号沿用[显式证明](../moving_static/EXPLICIT_ZH.md)。下文分别替换预算、相对运动损失和热噪声比较。使用[有理数核验](check_joint_window.py)和[格点包围](../moving_static/VOLUME_ZH.md)，不作新的物理积分。

## 1. 梯度与主动项共享一笔耗散

反设 $C\ge1000,\ \beta C\le b_0=1.25$。设 $G_s=I-sK$，$K=-\Delta$。对保留方向 $u$，置 $\Psi=u\nabla X$，以 $P$ 投影空间向量的每一分量。令 $.0648<s<.25$，
$$
 E_s=9\|\nabla u\|_{G_s}^2-2a\langle G_s\nabla u,\Psi\rangle+s\|\Psi\|^2/6,\quad
 D_s=9/(1-s)+.5832/(s-.0648).
$$
原式 (3) 左边至少为 $(1-4s)\|Xu\|^2/6+E_s$，因为 $\nabla(Xu)$ 的带宽至多为 2。分别配方得
$$
 E_s\ge d(s,s)\|\nabla u\|^2,\qquad
 \|9\nabla u-2a P\Psi\|^2\le D_s E_s .
$$
第二式用 $E_s\ge 9\|\nabla u-(a/9)P\Psi\|_{G_s}^2+(s-.0648)\|P\Psi\|^2/6$ 且
$9\nabla u-2aP\Psi=9(\nabla u-(a/9)P\Psi)-aP\Psi$。

固定 $s=.104,\ K_b=1.751$。按原式 (5)–(6) 对三项积分，取 $x,y,w\ge0,\ x+y+w\le1$，分别分配给场乘积、$E_s$、场导数。令
$$
 X_*=\frac{6K_b}{1-4s},\quad G_*=\frac{K_b}{d(s,s)},\quad M_*=\frac{K_b}{1-s}.
$$
因为 $1.001/2+b_0\le K_b$，原式 (6) 中 $X_*,G_*,M_*$ 对应的三条界成立，且
$\mathcal I[|9\nabla v-2aP(v\nabla X)|^2]\le D_s K_b y H/C$。这里 $H$ 为试探密度的熵。

取 $l=1,\ L^2=lC,\ h=.016,\ T=.1,\ e=1.001,\ m_2=1.071$。延迟选点第 1 节的反馈折线逐段以新 $b_0,C,l$ 核验，保留率超过 $.7331289$，删去最初的 $T$ 段后 $q'\ge q_0=.732$。原 (A)–(C) 均成立，其中
$$
 \mathcal F=1/l+4M_* w,\quad Y_*=\frac{4m_2 e h^2\mathcal F}{.935},\qquad
 Z_m^{1/4}=(230m\mathcal F)^{1/4}+[160(h+T)/C]^{1/4}.
$$
用到了 $\exp(2\beta(h+T))\le e$。末端标记只用于比较原倾斜轨道的联合矩。条件分部积分始终只用中间标记。

## 2. 用连续降权代替提前截断

从中间时刻向过去和未来各走一次，分别取平均长度上界、均方根长度上界和鞅系数
$$
 (u,v_0,k)=(h,h,18),\qquad (T/2,.578T,8).
$$
写 $u_i=U_h(y_i)$，$w_{i,r}=(\mathcal J U_r)(y_i)$。忽略中间概率 $p_i=0$ 的点。将
$|\exp(\beta(r-h))w_{i,r}-u_i|/|u_i|$ 在整段上由 $A_i+B_i(r)$ 上包。$A_i$ 包含起始平滑误差、非三次漂移绝对积分和鞅最大增量，都除以 $|u_i|$。$B_i(r)$ 为从中间出发到 $r$ 为止累计的三次漂移绝对积分除以 $|u_i|$，沿所走方向单调不减。按延迟选点第 3 节，采用原路径律和标记平均 $\langle\cdot\rangle$，有
$$
 \langle A^2\rangle^{1/2}\le a_\pm
 =\frac{e}{\sqrt{Cq_0}}\left(\sqrt{2.32G_* y}
 +.181 v_0\sqrt{D_s K_b y}+\sqrt{k u M_* w}\right).
$$
中间一项用上一节的联合耗散和 $\|\nabla\mathcal J\|\le.181$。过去取鞅上确界与末值之和，未来直接用正向 Doob 最大不等式。两段均未使用随机停止。

置 $\epsilon=.001$，
$$
 z_i(r)=(1-A_i-B_i(r)-\epsilon)_+,\qquad W_i=\int\sqrt{z_i(r)}\,dB_i(r).
$$
此处积分沿离开中间时刻的方向。因 $(z_i+\epsilon)|u_i|\le e|w_{i,r}|$ 在 $z_i>0$ 时成立，配方给出任意位置 $y'$ 上
$$
 z_i(r)p_i\le(eL)^2|U_r(y')|^2/(4\epsilon)
                +eL\sqrt{p_i}|U_r(y')-w_{i,r}|.
$$
乘 $j_i X_r^2$ 并如 (D) 的证明积分，首项用 (6)，第二项用 $14.1$ 的差商界和 (B)。于是
$$
 B^{-1}\mathbb E_*\sum_i p_i\int z_i(r)\int j_i X_r^2d\lambda\,|dr|
 \le Q_j=e^2u X_*x/(4\epsilon C)+e\sqrt{14.1G_*yu}\,Z_{1.001}^{1/2}.
$$
注意无下标的 $B=d L^2H$ 为归一化常数。将三次项中的 $X_rU_r$ 与 $\sqrt{z_i}X_r$ 用 Cauchy 分开，与 (D) 最后一步相同，得
$$
 \langle W\rangle\le d_\pm=e\sqrt{uX_*xQ_j/C}/(6 q_0).
$$

记每段终端权重为 $z_\pm$，暂略点指标，并设 $t=A+\epsilon$。直接积分得 $W=\tfrac23[(1-t)_+^{3/2}-z_\pm^{3/2}]$。有
$$
 1-\sqrt{z_\pm}\le t/2+2t^2+2W.
$$
确实，左边减 $2W$ 关于 $\sqrt{z_\pm}$ 为凸函数。上端点用 $1-\sqrt{1-t}\le(t+t^2)/2$，下端点用 $(1-t)_+^{3/2}\ge1-3t/2$ 和 $2t^2-3t/2+1/3>0$。当 $t\ge1$ 时直接成立。

设 $\eta=z_-z_+/e$。则
$$
 \langle1-\sqrt{\eta}\rangle\le L_0
 = e-1+\sum_{\pm}\left[(a_\pm+\epsilon)/2+2(a_\pm+\epsilon)^2+2d_\pm\right].
$$
过去整段在 $z_->0$ 时有 $(z_-+\epsilon)\sqrt{p_i}\le L|w_{i,r}|$，因过去的指数因子至多为 1。未来末端有 $z_+\sqrt{p_i}/e\le\sqrt{\hat p_i}$。故 (F) 原样成立。用 (C) 和 (A)，保持 $y,w$ 各自的份额，得到
$$
 Q=h f_2\left[\frac{X_*x}{4\epsilon C}+\sqrt{3.55G_* y/T}\,Z_3^{1/2}\right],
 \qquad Q_0=(\sqrt Q+\sqrt{3h f_2Y_*/C})^2 .
$$
这里仍取 $f(r)=(r/h)^{7/4}$，所以 $f_1=4/11,\ f_2=2/9,\ w_2=49/40$。

## 3. 原热噪声比较

令 $\sigma=.095$。对原式 (19) 的真实切向 $\Phi$，第 1 节给出
$$
 \int_0^h\left[\frac{1-4\sigma}{6}\|X_r^0\Phi\|^2+
 E_\sigma(\Phi,X_r^0)\right]dr
 \le(1-.59\sigma)/2+\beta h m_2<.473 .
$$
这里用了[格点估计](../moving_static/VOLUME_ZH.md)的 $\langle d_i,Kd_i\rangle>.59$，没有使用其限制 $\beta\le.001$ 的线性项估计。现在将
$\langle Db(X_r^0)a_i,\Phi\rangle$ 的扩散和主动项合并为
$-\langle\nabla a_i,9\nabla\Phi-2aP(\Phi\nabla X_r^0)\rangle$。用第 1 节的第二式和上述积分预算，对此项和三次项合做 Cauchy。原式 (20) 不变，质量项单独以上界 $\beta\sqrt{m_2}h f_1$ 计。由延迟选点第 5 节的同一逐路径比较得
$$
\begin{aligned}
 .836\le\rho\le{}&
 (\sqrt{X_*x}+\sqrt{8.01Y_*})\sqrt{\frac{w_2}{2\cdot4.18\,h C q_0}}
 +\sqrt{.473\left[\frac{Q_0}{6(1-4\sigma)q_0}+D_\sigma\cdot.334\,h f_2\right]}\\
 &+(.837+\sqrt{m_2})L_0+(b_0/C)\sqrt{m_2}\,h f_1 .
\end{aligned}
$$
全部估计在 $C\ge1000$ 时取 $1000$ 为最坏值。[脚本](check_joint_window.py)在 $x,y$ 的网格上，以下标 $i,j\ge0,\ i+j<90$ 遍历闭方格，分别用 $(i+1)/90,(j+1)/90,1-(i+j)/90$ 上包 $x,y,w$。边界 $x+y=1$ 也由闭方格覆盖。全部 4095 格的右端都小于 $.820213$，矛盾。

因此在 $\beta=0$ 有 $C<1000$。由[逐盒连续性](../moving_static/CONTINUE_ZH.md)，在 $\beta\le1/800$ 的首次达到 $C=1000$ 之处会有 $\beta C\le1.25$，已排除。即得所述固定区间。
