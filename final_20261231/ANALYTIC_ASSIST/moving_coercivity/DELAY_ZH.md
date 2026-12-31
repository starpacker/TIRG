# 用后时刻选点摊开四次耗散，固定非临界窗至 1/1000

**结论。** 对原三维 M1、固定物理驱动、零外场、原尖球及原噪声，充分大盒有
$$
 0\le\beta=-\tau\le1/1000\quad\Longrightarrow\quad
 C(R,\beta)<1200,\qquad V\operatorname{Var}_\mu(X_i)<2400.
$$
这里 $C$ 是最优熵常数，$X_i$ 是任意规范实 Fourier 坐标。[稳态极限](../moving/LIMIT_ZH.md)和[长波白噪声极限](../moving/WHITE_ZH.md)适用于整个区间。此界仍然没有达到 $\beta=.15625,.234$。

使用[显式证明](../moving_static/EXPLICIT_ZH.md)的记号和式号，并使用[反馈证明](../moving/FEEDBACK_ZH.md)第 1、2 节。改进的关键是给每个末窗附加一段均匀随机长度的未来轨道。用未来的速度再选一次点，把原本可能集中在末窗内的大场四次矩摊开。为控制两个时刻之间的速度差，在相对变化达到阈值时停止估计。以下是替换显式证明第 4–8 节的推导。

## 1. 参数及保留率

反设 $C\ge1200$ 且 $\beta C\le b_0=1.2$。显式证明第 1、3 节沿用，参数为
$$
 \begin{gathered}
 l=1.25,\quad L^2=lC,\quad s=.103,\quad r=.99s,\quad
 K_{\rm budget}=1.701,\\
 X_*=17.36,\quad G_*=.522,\quad U_*=9910,\quad M_*=1.90,\quad
 x+y+z+w\le1 .
 \end{gathered}
$$
$K_{\rm budget}$ 是式 (6) 之前的四项总预算系数。以下 $\mathcal F(w)=1/l+4M_*w$。式 (6) 仍按 $t\in[0,\infty)$ 积分。为区分时刻，在本篇以
$$
 p(u)=L^2u^2/(1+L^2u^2)
$$
表示选点概率。取反馈证明的相同折线结点，把其中 $r'(w)+2r(w)$ 换成 $r'(w)+2b_0r(w)$，累计质量上界换成
$\min(1,1.001(e^{2b_0 u}-1)/(2 b_0\cdot.935))$，$d$ 使用 $C=1200,l=1.25$ 下包。斜率仍非负且 $r'+2b_0 r\le2.5$。按同一个逐段有理数估计得原保留率
$$
 q=\mathcal I[p(v)]/(L^2 H)>.7443381 .
$$
常数均由[脚本](check_delay.py)核验。

## 2. 路径与两次选点

取 $h=.012,\ T=.062,\ B=d L^2H$。每个 $t\ge0$ 及 $a'\in[0,T]$，在长度 $h+a'$ 的原平稳轨道上用 $F_t(X_{h+a'})$ 倾斜，置 $U_s=v_{t+h+a'-s}(X_s)$，仍有显式证明的 (5)。$\mathbb E_*$ 表示积分 $dt\,da'/T$ 并对格网、路径与相应的选点取期望。令
$$
 u_i=U_h(y_i),\quad w_{i,s}=(\mathcal J U_s)(y_i),\quad
 p_i=p(u_i),\qquad \hat p_i=p(w_{i,h+a'}).
$$
在给定路径后分别按 $p_i$ 或 $\hat p_i$ 独立选点，称为中间和末端标记。对原轨道泛函有
$$
 \langle b\rangle=(q'B)^{-1}\mathbb E_*\sum_i p_i b_i,
 \qquad q'B=\mathbb E_*\sum_i p_i,\qquad q_0=.744\le q'\le1.
$$
事实上中间时刻的密度是 $F_{t+a'}$，丢掉的保留率最多
$1.001(e^{2b_0 T/C}-1)/(2b_0\cdot.935)$。末端标记的总期望也不超过 $B$，用 $p(w)\le L^2w^2$ 及 $\mathcal J$ 收缩即可。任一固定 $a',s$ 的位置或导数预算，积分 $t$ 时仅删去一段非负积分，故 (6) 仍给上界。

按显式证明 (10)–(13)，置 $m_2=1.071,Y_*=.0056\mathcal F(1-x)/\mathcal F(1)$。比较常数保留了 $\mathcal F(w)\le\mathcal F(1-x)$。在 $[0,h]$ 仅对中间标记条件化时，其过去的条件律与用 $F_{t+a'}$ 和同一组选点直接倾斜完全相同。仍有原转移比较 $X^0$ 及
$$
 \mathbb E_*\sup_{s\le h}\|X_s-X^0_s\|_\lambda^2\le Y_* B/C,
 \qquad
 \mathbb E_*\sum_{i\text{ 中间选中}} |X_h^0(y_i)|^2
 \le (B/C)(\sqrt{X_* x}+\sqrt{8.01 Y_*})^2 .
 \tag{A}
$$
需要未来时，按原倾斜过程从 $X_h$ 延续，原转移 $X^0$ 使用的条件 Brownian 运动不再向后参与。

对核 $L_i=K_i$ 或 $j_i$ 分别取 $m=3$ 或 $1.001$，记
$$
 Z_m(w)^{1/4}=(230m\mathcal F(w))^{1/4}+(160(h+T)/C)^{1/4}.
$$
有以下三个四矩估计
$$
 \mathbb E_*\sum_i P_i \int_I\int L_i|X_s|^4 d\lambda ds
 \le C B Z_m(w).
 \tag{B}
$$
其中 $(P_i,I)$ 可为 $(p_i,[0,h])$、$(p_i,[h,h+a'])$，或在一条固定长 $h+T$、倾斜 $F_t(X_{h+T})$ 的轨道上取 $(\hat p_i,[0,h+T])$，此时末端标记在 $h+T$，省去 $a'$ 平均。

* 第一种与显式证明 (12) 相同。第三种的标记使用 $\mathcal J$，因随机平移格网平均后 $\int|\mathcal J\partial v|^2\le\int|\partial v|^2$，标记 Fisher 信息仍满足 (10)。
* 对第二种，从 $h$ 的条件边缘起步，其平均熵仍至多 $\mathcal F(w)B$。给定中间标记和 $X_h$ 后，未来只是原倾斜路径，附加漂移 $2U_s$。所以所有标记加权后，未来控制满足 $\mathbb E_*\int_h^{h+a'}|\theta_s|^2ds\le2TH\le2T m_2\mathcal F(w) B/C$。这里 $\sqrt{2D}\theta_s=2U_s$。同噪稳态比较仍可用 (11)。
* 三种情形都可将 (11) 的时间常数以 $h+T$ 上包，四次项系数仍小于 230。用核的格网和上界和稳态四矩 160 即得 (B)。

固定 $f(s)=(s/h)^{7/4}$，$f_1=4/11,f_2=2/9,w_2=49/40$。对末端标记尤其得到
$$
 \mathbb E_*\sum_i \hat p_i\int_0^h f(s)^2\int K_i |X_s|^4d\lambda ds
 \le (h f_2/T) C B Z_3(w).
 \tag{C}
$$
确实，长 $h+a'$ 的轨道是固定长 $h+T$ 轨道最后 $h+a'$ 段的边缘。左侧在每个固定 $s$ 使用的是该长轨道中时刻 $s+T-a'$ 的场和同一末端的标记。故 $a'$ 平均至多给整段积分除以 $T$。此处保留了末端标记与每一时刻场的真实联合律。

## 3. 在相对变化过大前追踪速度

本节和下一节置 $e=1.0002\ge \exp(\beta(h+T)),\ \delta=.70,\ \epsilon=.001$。对 $u_i\ne0$ 从 $s=h$ 向前和向后分别跟踪
$$
 R_i(s)=|\exp(\beta(s-h))w_{i,s}-u_i|/|u_i|
$$
直到首次达到或超过 $\delta$ 或用尽区间。记得到的两段为 $I_{i,-}\subset[0,h]$ 和 $I_{i,+}\subset[h,h+a']$。起始已越界时两段均取零长。以 $r_{i,-}$ 表示过去整段 $R_i$ 上确界截到 $\delta$，以 $r_{i,+}$ 表示未来停止位置上的 $R_i$ 截到 $\delta$。若 $u_i=0$，该点无中间权重，可取 $r_{i,\pm}=0$ 且区间为空。

下列参数中 $v$ 仅为时间长度的均方上界，$u$ 为平均长度上界，$k$ 对应鞅估计。过去和未来依次取
$$
 (u,v,k)=(h,h,18),\qquad (T/2,.578T,2).
$$
这里 $.578>1/\sqrt3$。定义
$$
 \begin{split}
 D_m&=(230m\cdot4M_*)^{1/4}
          \sqrt{(1-x+1/(4lM_*))/2}+(160(h+T)(1-x)/C)^{1/4},\\
 d_1^2&=\frac{1-x}{C q_0}\left[
 (\sqrt{2.32G_*}+.181v\cdot9\sqrt{G_*})^2+
 kuM_*+(.181v\cdot.624)^2 U_*\right],\\
 Q_j&=\left(uX_*x/(4\epsilon C)+\sqrt{14.1 G_* u}\,D_{1.001}^2\right)/.298,
 \qquad d_2=\frac{\sqrt{uX_* x Q_j/C}}{6q_0},\\
 a_\pm&=ed_1,\qquad b_\pm=ed_2.
 \end{split}
$$
存在非负随机量 $A_{i,\pm},B_{i,\pm}$ 使
$$
 r_{i,\pm}\le A_{i,\pm}+B_{i,\pm},\qquad
 \langle A_\pm^2\rangle^{1/2}\le a_\pm,\qquad
 \langle B_\pm\rangle\le b_\pm .
 \tag{D}
$$

证明如下。两边都在未抽标记的路径律下对 (5) 应用 $\mathcal J$ 并乘 $\exp(\beta(s-h))$，线性质量项抵消。起始平滑误差、扩散项、主动项与显式证明 (14) 相同。按 $\mathbb E_*\sum_i$ 的二范数，以 $\sqrt{dH/C}$ 为单位，三项分别至多为
$$
 \sqrt{2.32G_*y},\qquad e\cdot .181v\cdot9\sqrt{G_*y},\qquad
 e\cdot .181v\cdot.624\sqrt{U_*z}.
$$
对漂移取整段绝对积分作上界，先固定 $a'$ 后平均平方，故未来可用 $v=.578T$。过去的鞅用整段上确界和末值，按显式证明取 $3e\sqrt{2hM_*w}$，**没有**对反向首达时刻用可选停止。未来的停止时刻相对正向滤过适应，逐点用停止 Itô 等距，再用整段二次变差上界，给 $e\sqrt{2uM_*w}$。$\sqrt{p_i}/|u_i|\le L$ 和 $y+z+w\le1-x$ 给出 (D) 中 $ed_1$。这里 $A_{i,\pm}$ 是上述各项绝对值之和除以 $|u_i|$。

为估计剩余三次项，在停止前 $|w_{i,s}|\ge(1-\delta)|u_i|/e$。因此对任意空间位置 $r'$ 有
$$
 .298\,p_i\le\frac{L^2}{4\epsilon}|U_s(r')|^2
         +L\sqrt{p_i}|U_s(r')-w_{i,s}| ,
$$
由 $(1-\delta)/e-\epsilon>.298$ 及配方即得。乘 $j_i X_s^2$ 对相应停止区间积分。首项由 (6) 给 $B uX_* x/(4\epsilon C)$。第二项用 Cauchy，把 $\sqrt{p_i} X_s^2$ 的平方交给 (B)，另一因子用
$$
 E_{\rm grid}\sum_i\int j_i|U_s-w_{i,s}|^2d\lambda
 =d(\|U_s\|_\lambda^2-\|\mathcal J U_s\|_\lambda^2)
 \le14.1 d\|\nabla U_s\|_\lambda^2 .
$$
最后一步用显式证明第 3 节的乘子。连续极限 $1-j_0(r)^2\le 2(1-j_0(r))\le14 r^2$ 由其多项式直接得出，格点上用同一差商一致收敛。又有 $[y Z_m(w)]^{1/4}\le D_m$，与式 (17) 同理。把两项合并，得到
$$
 \mathbb E_*\sum_i p_i\int_{I_{i,\pm}}\int j_i X_s^2d\lambda ds\le B Q_j.
$$
令 $B_{i,\pm}$ 为相应三次项绝对积分除以 $|u_i|$，只需估计一阶矩。由 $\sqrt{p_i}/|u_i|\le L$ 并在全部变量上作 Cauchy，
$$
 \begin{split}
 \langle B_\pm\rangle
 &\le \frac e{6 q' B}
 \left(L^2\mathbb E_*\sum_i\int_{I_{i,\pm}}\int j_i |X_s U_s|^2d\lambda ds\right)^{1/2}
 (B Q_j)^{1/2}\\
 &\le\frac e{6 q' B}\left(uX_*x B/C\right)^{1/2}(B Q_j)^{1/2}
 \le ed_2 .
 \end{split}
$$
上式对零权重点的所有比值约定为零。这样就得到了 (D)。

## 4. 从中间标记换到末端标记

若 $r_{i,-}$ 或 $r_{i,+}$ 等于 $\delta$，令 $\eta_i=0$，否则令
$$
 \eta_i=e^{-1}(1-r_{i,-}-\epsilon)(1-r_{i,+}),
$$
这里单独的 $e$ 指常数 $1.0002$。对 $r<\delta$ 置 $\ell(r)=1-\sqrt{1-r-\epsilon}$，另置 $\ell(\delta)=1$。若 $r\le A+B'$ 且 $A,B'\ge0$，则
$$
 \ell(r)\le [(1+2\epsilon)A+\epsilon+\epsilon^2+4A^2]/2+1.72 B'.
$$
对 $r<\delta$，用 $1-\sqrt{1-v}\le(v+v^2)/2$ 于 $v=\min(A,r)+\epsilon$，余段导数小于 $1.72$。对 $r=\delta$，只需
$A/2+2A^2+1.72(\delta-A)\ge1$，判别式为负。于是
$$
 \langle 1-\sqrt{\eta}\rangle\le
 L_0=e-1+\sum_{s\in\{-,+\}}\left[
 \frac{(1+2\epsilon)a_s+\epsilon+\epsilon^2+4a_s^2}2+1.72 b_s\right].
 \tag{E}
$$

在 $\eta_i>0$ 时，整个过去区间均有
$(1-r_{i,-})\sqrt{p_i}\le L |w_{i,s}|$，末端有
$(1-r_{i,+})\sqrt{p_i}/e\le\sqrt{\hat p_i}$。后者用到了 $\sqrt{p(cu)}\ge c\sqrt{p(u)}$ 对 $0\le c\le1$ 成立。从而对 $s\in[0,h]$ 和每个位置 $r'$ 都有
$$
 \eta_i p_i\le \frac{L^2}{4\epsilon}|U_s(r')|^2+
                L\sqrt{\hat p_i}\, |U_s(r')-w_{i,s}| .
 \tag{F}
$$
具体地，先用 $(1-r_{i,-}-\epsilon)p_i\le L^2|U_s|^2/(4\epsilon)+L\sqrt{p_i}|U_s-w_{i,s}|$，再乘 $(1-r_{i,+})/e$。若 $\eta_i=0$，(F) 自动成立。

乘 $f(s)^2 K_i X_s^2$ 求和积分。用 (6)、显式证明 (9) 和本篇 (C)，得到
$$
 B^{-1}\mathbb E_*\sum_i \eta_i p_i\int_0^h f^2\int K_i X_s^2 d\lambda ds
 \le Q=h f_2\left(\frac{X_*x}{4\epsilon C}
             +\sqrt{3.55G_*/T}\,D_3^2\right).
$$
这里差值项的 Cauchy 两因子分别平方后上界是
$3.55G_*y h f_2 B/C$ 和 $(h f_2/T) C B Z_3(w)$。从原路径换到中间标记的条件比较 $X^0$，由 (A) 及 $\sum_i K_i\le3$，按显式证明 (18) 取
$$
 Q_0=\left(\sqrt Q+\sqrt{3h f_2 Y_*/C}\right)^2 .
$$
左侧此时使用中间选中点求和而不再显式乘 $p_i$。所有用到 $\hat p_i$ 的估计都在换到 $X^0$ 之前完成。

## 5. 原热噪声与区间跨越

用显式证明第 7 节的原转移及切向矩阵。分部积分只在中间标记条件下进行，$\eta_i$ 不进入 Brownian 分部积分。其后的逐路径比较可乘 $\sqrt{\eta_i}$，无需其适应或与噪声独立。梯度参数取 $.12,.0648$，记 $t_X=(1-4\cdot.12)/6,\ t_A=(.12-.0648)/6$。在 (19) 中保留终态的准确度量，$\langle d_i,Kd_i\rangle\to3/5$，所以右端可用
$$
 (1-.12\cdot.59)/2+\beta h m_2<.465 .
$$
又 $\|Ka_i\|^2\to5/33<.39^2$，这是径向权 $r^2(1-r^2)^2dr$ 下的 $r^4$ 均值。故 $\|(-9K+\beta)a_i\|\le9\cdot.39$，由平方展开及 $\|\nabla a_i\|^2\to1/3$ 得到。因 $\rho^2\to.7$，还可用 $\rho<.837$。最终式 (21) 变为
$$
 \begin{split}
 .836\le\rho\le{}& (\sqrt{X_*x}+\sqrt{8.01Y_*})
       \sqrt{\frac{w_2}{2\cdot4.18\,h C q_0}}\\
 &+\sqrt{.465\left(\frac{Q_0}{36t_X q_0}
                       +\frac{.39\cdot.334\,h f_2}{t_A}\right)}\\
 &+(.837+\sqrt{m_2})L_0+9\cdot.39\sqrt{m_2}\,h f_1 .
 \end{split}
$$
[有理数脚本](check_delay.py)按显式证明第 8 节的方式将 $x$ 分为 360 个闭区间，右端上界小于 $.828502$，产生矛盾。所有估计在 $C\ge1200$ 时均以 $1200$ 为最坏值。故 $\beta=0$ 时 $C<1200$，由[固定盒连续性](../moving_static/CONTINUE_ZH.md)，在 $\beta\le1/1000$ 时不能首次达到 $1200$。此计算只核验确定性不等式，未使用物理积分或确认集。
