# 原固定驱动模型的显式非临界窗

对原三维 M1、零外场、物理尖球、$a=.18\sqrt3$，取 $\beta=-\tau$。充分大盒在下列**固定**区间有体积一致界
$$
 \boxed{\quad 0\le\beta\le 1/6000
 \quad\Longrightarrow\quad
 C(R,\beta)<1800,\qquad V\operatorname{Var}_\mu(X_i)<3600.\quad}         \tag{1}
$$
$C$ 是 $\operatorname{Ent}_\mu(g)\le CD E_\mu(|\partial g|^2/g)$ 的最优常数，$X_i$ 是任一规范实 Fourier 坐标。中心化观测的 $L^2$ 弛豫率至少 $1/3600$。这个数值区间不覆盖 $.15625$ 和 $.234$，也未给出最小适用盒长。核验采用[有理数脚本](check_explicit.py)，无新增物理积分、模拟或确认集读取。

沿用[体积一致证明](../moving/UNIFORM_ZH.md)和[时空选点](../moving/MASK_ZH.md)的记号。这里另建定量版本。先给参考解也施加一部分速度控制，使两解只在大速度处产生显著差异。若熵接近最优，裁剪后至少保留一部分确定的能量。再用两个不同的带限核，分别追踪这部分速度和测试原热噪声。末段采用逐路径切向矩阵，避免把依赖整段轨道的权重带进鞅恒等式。

## 1. 参数、度量和熵预算

空间平均为 $dy$，$V=R^3$，$D=1/V$，$d\lambda=Vdy$。无下标二范数取 $dy$，$\|u\|_\lambda^2=\int |u|^2d\lambda$。原漂移和加性噪声为
$$
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\qquad
 \sqrt{2D}\,dW,\qquad K=-\Delta .
$$
$P$ 是物理半径 1 的原正交投影，$\nabla$ 为空间微分，$\partial$ 为场微分。以 $\mu$ 表示真稳态，$P_t$ 为真标量半群。充分大盒 $4.18\le n=N/V\le4.2$，$N$ 为实维数。

以下证明充分大盒不可能同时有
$$
 C=C(R,\beta)\ge1800,\qquad 0\le\beta C\le b_0=.30 .                     \tag{2}
$$
所有上界在 (2) 下给出。取 $G_s=I-sK$，$M=G_{.065}^{-1}$，$g_0=.935$。由[漂移配方](../response/RESPONSE_ZH.md)对 $0<r\le s$ 有
$$
\begin{aligned}
 -\langle G_s u,Db^T u\rangle+\beta\|u\|_{G_s}^2
 &\ge \tfrac{1-4s}6\|Xu\|^2+\tfrac{s-r}6\|u\nabla X\|^2
       +d(s,r)\|\nabla u\|^2,\\
 d(s,r)&=\min_{v\in\{1-s,1\}}(9v-.5832v^2/r).
\end{aligned}                                                          \tag{3}
$$
这是把 $r\|u\nabla X\|^2/6$ 用于主动交叉项后，保留 $G_s^2$ 的频率权。取 $s=r=.065$ 并沿割线积分，$\delta=Y-Z$ 时
$$
 \langle M\delta,b(Y)-b(Z)\rangle
 \le\beta\|\delta\|_M^2-
 \max\{\kappa_d\|\delta\|_4^4,\kappa_w\|M\delta\|_4^4\},\quad
 \kappa_d=.00932,\quad\kappa_w=.00666 .                                 \tag{4}
$$
确实，耗散至少为 $(1-4s)\|\delta M\delta\|^2/72$。带限场有 $\|Kf\|_4\le3\|f\|_4$，故 $\|\delta M\delta\|\ge(1-3s)\|M\delta\|_4^2$。反向利用
$\int\delta^3 K\delta\ge0$，展开 $M$ 到一次后用几何级数，有
$\|\delta M\delta\|\|\delta\|_4^2\ge\int\delta^3 M\delta\ge[1-(3s)^2/(1-3s)]\|\delta\|_4^4$。
另有 $E_\mu X(y)^4\le160$。用[径向界](CONTINUE_ZH.md)第 1 节对 $\|X\|^2$ 取稳态期望，$Q=E_\mu\int X^4dy$ 满足 $Q/36\le4.2+\beta\sqrt Q$，再用平移不变性即得。

取光滑、正且有上下界、紧集外恒定的概率密度 $g$，使 $H=\operatorname{Ent}_\mu g>0$ 且 $D E_\mu (|\partial g|^2/g)\le1.001 H/C$。由[有限盒证明](CONTINUE_ZH.md)可如此选取。记
$$
 F_t=P_tg,\quad \nu_t=F_t\mu,\quad H_t=\operatorname{Ent}_\mu F_t,\quad
 v_t=D\partial\log F_t,\quad J_t=E_{\nu_t}\|v_t\|_\lambda^2 .
$$
记 $\mathcal I[f]=\int_0^\infty E_{\nu_t}\int f_t\,d\lambda\,dt$。平稳熵公式给 $-H'_t=J_t,\ H_t\le H e^{-t/C}$。按[体积一致证明](../moving/UNIFORM_ZH.md)第 2 节，在长度 $S$ 的原平稳轨道上按 $F_t(X_S)$ 倾斜，则边缘为 $\nu_{t+S-s}$，新漂移 $b+2v_{t+S-s}$，且
$$
 U_s=v_{t+S-s}(X_s),\qquad dU_s=-Db(X_s)^TU_s\,ds+
       \sqrt{2D}\,\partial v_{t+S-s}(X_s)\,dW'_s .                      \tag{5}
$$
用 (3) 于 $U$ 即得 $J_t\le 1.001 e^{2\beta t}H/(g_0 C)$。另取 $s=.11,\ r=.975s$，把加权速度的平方等式从 0 积至无穷，除以 2，四个正项的总预算至多 $J_0/2+\beta H\le .801 H/C$。因此有 $x,y,z,w\ge0$，$x+y+z+w\le1$，使
$$
\begin{aligned}
 \mathcal I[|X v|^2]&\le X_* x H/C,&
 \mathcal I[|\nabla v|^2]&\le G_* y H/C,\\
 \mathcal I[|v\nabla X|^2]&\le U_* z H/C,&
 \mathcal I[D|\partial v|^2]&\le M_* w H/C,\\
 (X_*,G_*,U_*,M_*)&=(8.59,.225,1750,.90).
\end{aligned}                                                          \tag{6}
$$
这里 $y$ 作为预算比例使用时不代表空间变量。分母依次为 (3) 中对应系数与 $1-s$。以下保留同一预算约束。

## 2. 参考解接受裁剪速度，得到显式下界

取 $l=1.3$，$L^2=lC$，定义
$$
 p(u)=\frac{L^2u^2}{1+L^2u^2},\qquad
 m(u)=\frac{u}{\sqrt{1+L^2u^2}},\qquad
 q=\frac{\mathcal I[m(v)^2]}{H}.
$$
显然 $q\le1$。我们证明
$$
 q>.478.                                                               \tag{7}
$$

取 $A=4.5,\ c=.11,\ T=AC$。$Y$ 为按 $g(Y_T)$ 倾斜的路径，初态 $\nu_T$，新漂移 $b+2v_{T-s}$。从同一起点、用同一新噪声运行 $Z$，先在 $0\le s\le T-cC$ 用额外漂移 $2P m(v_{T-s}(Y_s))$。记 $R_s=VE\|Y_s-Z_s\|_M^2$。由于 $M\delta$ 在保留球中，额外漂移的投影在配对中消掉。由 (4) 对 $M\delta$ 用四次 Young 得
$$
 R'_s\le 2\beta R_s+3(2\kappa_w)^{-1/3}\cdot .293 L^{2/3} J_{T-s}.
$$
用了 $|u-m(u)|^{4/3}\le .293 L^{2/3}u^2$。系数的立方为 $(d-1)^3/[d^4(d+1)]$ 的上界，其中 $d=\sqrt{1+L^2u^2}$，极大点 $1+\sqrt3$。由 $J=-H'$ 分部积分，
$$
 R_{T-cC}\le 3(2\kappa_w)^{-1/3}\cdot .293 L^{2/3} H D_0,\qquad
 D_0=e^{-c}\left(1+2b_0\frac{1-e^{-(1-2b_0)(A-c)}}{1-2b_0}\right).
$$

在最后 $cC$ 内改用额外漂移 $2v_{T-s}(Y_s)+(Y_s-Z_s)/(T-s)$。由 (4)，差的 $M$ 范数至多为本段初始值乘 $e^{\beta(s-T+cC)}(T-s)/(cC)$，故 $Z_T=Y_T$。任一这种适应控制 $u_s$ 有
$$
 H\le H_T+\frac14 E\int_0^T\|u_s\|_\lambda^2ds .
$$
直接对 $\log F_{T-s}(Z_s)$ 作 Itô 公式，漂移 $-D|\partial\log F|^2+u_s\cdot\partial\log F$ 至多 $|u_s|^2/(4D)$，取两端期望即证。末段可先停在 $T-\epsilon$ 再取极限。首段控制代价至多 $qH$，末段用二范数三角不等式。令 $\phi(t)=(e^t-1)/t$，得到
$$
 q\ge1-e^{-A}
 -\left[
 \sqrt{\frac{1.001c e^{2b_0c}}{g_0}}
 +\sqrt{\frac{3(2\kappa_w)^{-1/3}\cdot .293\,(lC)^{1/3}D_0\phi(2b_0c)}{4c C}}
 \right]^2 .
$$
取 $C=1800$ 是最坏情形，右边大于 $.479329$。以下取 $q_0=.478$。

## 3. 两种带限核与格网

取每维 $m_0=\lfloor R\rfloor+1$ 个等距点，共同均匀随机平移，记 $y_i$，$d=m_0^3/V\in[1,1.001]$。任一空间函数的点值和经平移平均等于 $d$ 倍 $\lambda$ 积分。保留空间函数的点值平方和在**每一平移**下至多为 $8d$ 倍 $\lambda$ 平方积分，因为每个余数类每维至多含两个坐标。

对物理频率 $k$，取 $\psi(k)=(1-|k|^2)_+$。以 $a_i$ 表示 Fourier 系数正比于 $\psi(k)e^{-ik\cdot y_i}$，且 $\|a_i\|=1$ 的实函数。以 $\tilde a_i$ 表示用 $\psi(2k)$ 代替 $\psi(k)$ 的函数。定义
$$
 K_i=a_i^2/V,\quad j_i=\tilde a_i^2/V,\quad
 (\mathcal J u)(y_i)=\int j_i u\,d\lambda .
$$
两核 $\lambda$ 积分均为 1。$j_i$ 本身在保留球内。记 $d_i$ 为归一化点值向量，即 $\langle d_i,X\rangle=X(y_i)/\sqrt N$。充分大盒有
$$
 \rho=\langle a_i,d_i\rangle\ge .836,\quad\|\nabla a_i\|^2\le .334,\quad
 \sum_i j_i=d,\quad \sum_i K_i\le3 .                                    \tag{8}
$$
另有
$$
\begin{aligned}
 \|(\mathcal J-I)u\|^2&\le 2.32\|\nabla u\|^2,\qquad
 \|\nabla\mathcal J\|_{2\to2}\le.181,\\
 E_{\rm grid}\sum_i\int K_i(r)|u(r)-(\mathcal J u)(y_i)|^2d\lambda(r)
 &\le 3.55d\|\nabla u\|_\lambda^2 .                                     \tag{9}
\end{aligned}
$$

核常数可直接验证。$\rho^2$ 与 $\|\nabla a_i\|^2$ 分别趋于 $.7,1/3$。以 $\lambda$ 卷积归一化，两核的乘子在频率长度 $r$ 处趋于 $p_0(r),j_0(r)=p_0(2r)$，其中
$$
 p_0(r)=1-7r^2/4+35r^3/32-7r^5/64+3r^7/512\quad(0\le r\le2)
$$
在球外续零。这是 $\psi$ 的归一化自相关。沿两球中心连线取坐标 $z$，横向半径平方为 $t$，积分为
$$
 \frac{105}{16}\int_0^{1-r/2}\int_0^{1-(z+r/2)^2}
 [1-(z-r/2)^2-t][1-(z+r/2)^2-t]\,dt\,dz .
$$
格点和由 Riemann 极限得到。即使 $r\downarrow0$，$(1-p_0(r))/r^2$ 的相应离散量仍趋于连续延拓值。因为分子是 $\psi$ 平移差平方和除以两倍平方和，差商在球面外任一固定距离处一致趋于方向导数，在薄壳内一致有界，取方向子列即可。同理适用于 $j_0$。

格网求和只留频率 $m_0\mathbb Z^3/R$，故 $j_i$ 只留常数。$K_i$ 额外至多有 6、12、8 个模，极限半径分别为 $1,\sqrt2,\sqrt3$，用相位绝对值即得 (8)。(9) 的三个极限乘子检验分别是
$$
 (1-j_0)^2/r^2<2.32,\quad r j_0<.181,\quad
 (1-2j_0p_0+j_0^2)/r^2<3.55 \quad(0\le r\le1).
$$
脚本分段换到 Bernstein 基检验全部系数，余量严格。

## 4. 联合选点的熵和两种同噪比较

置 $h=.006,\ B=dL^2 H$。用 $\mathbb E_*$ 表示对 $0\le t<\infty$ 积分，并对格网、按 $F_t(X_h)$ 倾斜的长 $h$ 轨道及后述选点取期望。抽取标记前写 $U_s=v_{t+h-s}(X_s)$，$u_i=U_h(y_i)$。给定轨道，以 $p_i=p(u_i)$ 条件独立选择位置，集合记为 $S$。则
$$
 \mathbb E_* |S|=qB .
$$
记 $\mathcal F(w)=1/l+4 M_* w$。与[联合选点推导](../moving/MASK_ZH.md)第 1 节相同，固定时间和格网后，末态联合密度可写为 $F_t(X)q_S(X)$，$q_S$ 为标记条件概率。设 $\pi_S=E_\mu(F_t q_S)$，只在正质量处设 $g_S=F_t q_S/\pi_S$。因
$p'(u)^2/(p(u)(1-p(u)))\le4L^2$，有
$$
 \int_0^\infty E_{\rm grid}\sum_S\pi_S D E_\mu\frac{|\partial g_S|^2}{g_S}\,dt
 \le H+4 L^2d M_* w H/C\le\mathcal F(w) B/C .                            \tag{10}
$$
零密度处以平方根形式处理。由最优常数，平均条件末态熵至多 $\mathcal F(w)B$。给定标记，初态密度为 $P_h g_S$，条件路径熵为两端熵差，增加漂移 $\sqrt{2D}\theta_s$ 后可用新的 Brownian 运动表示该轨道。由 (3) 取 $s=r=.065$ 的粗梯度界，令 $m_2=1.071> e^{2\beta h}/g_0$，则
$$
 \mathbb E_*\int_0^h|\theta_s|^2ds\le 2m_2 h\mathcal F(w)B/C .
$$
即用 $J_s(g_S)\le m_2 J_0(g_S)$ 对熵差积分。也可用点起始的 Gaussian 对数 Sobolev 先估熵差，因共同度量给终点的 Cameron–Martin Lipschitz 常数平方至多 $2Dhm_2$。密度鞅控制公式可先局部化，再用熵差去掉停时。无穷时间的积分在每个非负估计中均可先截断。

给定标记后有两个比较。第一，从同一个起点，用同一新噪声，撤掉控制得原过程 $X^0$。第二，用[运输界](../moving/UNIFORM_ZH.md)式 (7) 的显式系数 $4C/g_0$，把条件初态与 $\mu$ 耦合，以同一新噪声运行稳态参考 $Z$。记 $Y_*=.00073$。我们有
$$
\begin{aligned}
 \mathbb E_*\sup_{s\le h}\|X_s-X^0_s\|_\lambda^2&\le Y_* B/C,\\
 \mathbb E_*\int_0^h\int |X_s-Z_s|^4d\lambda\,ds&\le230\,\mathcal F(w) C B .
\end{aligned}                                                          \tag{11}
$$
核对常数时，对任一差 $\delta$ 写 $r_s=\sqrt V\|\delta_s\|_M$。由 (4) 得
$$
 e^{-2\beta h}r_h^2+2\kappa_d\int_0^h e^{-2\beta s}\int|\delta_s|^4d\lambda\,ds
 \le\left(r_0+\sqrt{2/g_0}\int_0^h|\theta_s|ds\right)^2 .
$$
确实，先得 $e^{-\beta s}r_s\le r_0+\sqrt{2/g_0}\int_0^s|\theta|$，再代回平方微分不等式。第一比较 $r_0=0$，代入给 $4m_2 e^{2\beta h} h^2\mathcal F(1)/g_0\le Y_*$。第二比较 $\mathbb E_* r_0^2\le4C\mathcal F(w)B/g_0$，所以四次项系数至多
$4 e^{2\beta h}(1+h\sqrt{m_2}/C)^2/(2g_0\kappa_d)<230$。

若 $L_i$ 为 $K_i$ 或 $j_i$，分别取 $m=3$ 或 $1.001$。由 (8)、(11) 和 $Z$ 在每个标记下都是稳态，
$$
 \mathbb E_*\sum_{i\in S}\int_0^h\int L_i |X_s|^4d\lambda\,ds
 \le Z_m(w) C B,\qquad
 Z_m(w)^{1/4}=(230m\mathcal F(w))^{1/4}+(160h/C)^{1/4}.                \tag{12}
$$
这是用四范数三角不等式和 $q\le1$。由 $p_i\le L^2u_i^2$、格网平移平均、(6) 和第一比较，对原转移端点有
$$
 \mathbb E_*\sum_{i\in S}|X_h^0(y_i)|^2
 \le (B/C)(\sqrt{X_*x}+\sqrt{8.01Y_*})^2 .                             \tag{13}
$$

## 5. 速度变化的损失

对每个位置令 $w_{i,s}=(\mathcal J U_s)(y_i)$，设
$$
 r_i=\min\!\left(1,\sup_{0\le s\le h}
       |e^{\beta(s-h)}w_{i,s}-u_i|/|u_i|\right).
$$
$u_i=0$ 可令 $r_i=0$，该位置选中概率为零。记 $\langle a\rangle=(qB)^{-1}\mathbb E_*\sum_{i\in S}a_i$。下列界适用于每个 $0\le b_i\le1$ 的原轨道泛函，$b_i$ 取值不依赖标记，
$$
 \langle b r\rangle\le d_1\langle b^2\rangle^{1/2}
                 +d_2\langle b^4\rangle^{1/4},                          \tag{14}
$$
其中
$$
\begin{aligned}
 d_1^2 &=
 \frac{1-x}{C q_0}
 \left[(\sqrt{2.32 G_*}+.181 h\cdot9\sqrt{G_*})^2
   +18h M_*+(.181 h\cdot .624)^2 U_*\right],\\
 d_2&=\frac{\sqrt{h X_* x/C}}{6q_0}
        (h C q_0 Z_{1.001}(1))^{1/4}.
\end{aligned}
$$

证明时，在 (5) 中先不抽标记。$e^{\beta(s-h)}w_{i,s}$ 的线性质量项消掉，端点误差 $w_{i,h}-u_i$ 由 (9) 给系数 $\sqrt{2.32 G_* y}$。具体说，误差的 $\mathbb E_*\sum_i$ 平方范数上界为 $d H/C$ 乘这个系数的平方。其他项也以此为单位。下列计算用到对每个固定 $s$，在 $t$ 上积分相当于从 $h-s$ 开始积分，因此 (6) 仍给同一上界。

* 鞅从零开始，任一时刻与末态之差的上确界二范数至多为末态二范数的 3 倍，由 Doob 和三角不等式。故鞅系数为 $3\sqrt{2h M_* w}$。
* 线性二阶项的积分用 $\|\mathcal J K U\|\le .181\|\nabla U\|$。主动项先与 $j_i$ 配对，等于对 $U\nabla X$ 作卷积散度乘 $2a$，故其二范数至多 $.181\cdot .624\|U\nabla X\|$。时间绝对积分的两项系数分别为 $.181h\cdot9\sqrt{G_* y}$ 和 $.181h\cdot .624\sqrt{U_* z}$。

在 $\sum p_i b_i/|u_i|$ 加权下用 $\sqrt{p_i}/|u_i|\le L$ 和 Cauchy，以上总系数再乘 $\langle b^2\rangle^{1/2}/\sqrt{Cq}$。由 $y+z+w\le1-x$ 得 (14) 第一项。此处鞅只在无标记的轨道律上估计。

剩下的三次漂移因 $j_i$ 是保留方向，可直接用 $\int j_i X_s^2 U_s d\lambda/6$。在绝对积分中对 $X_s U_s$ 和 $X_s$ 作 Cauchy，得到归一化上界
$$
 \frac1{6qB}
 \left(L^2\mathbb E_*\sum_i\int_0^h\!\!\int j_i |X_s U_s|^2d\lambda\,ds\right)^{1/2}
 \left(\mathbb E_*\sum_{i\in S} b_i^2
       \int_0^h\!\!\int j_i X_s^2d\lambda\,ds\right)^{1/2}.
$$
首括号内至多 $h X_* x B/C$，第二括号内由 (12) 至多
$(h q B\langle b^4\rangle)^{1/2}(C B Z_{1.001}(1))^{1/2}$，故得第二项。

在 (14) 分别取 $b_i=1,r_i$。定义 $R_0=1,\ R_{j+1}=\min(R_j,d_1\sqrt{R_j}+d_2 R_j^{1/4})$。有
$$
 \langle r\rangle\le d_1+d_2,\qquad
 \langle r^2\rangle\le R_9 .
$$
取 $\epsilon=.001$，$\eta_i=(1-r_i-\epsilon)_+$，得到
$$
 \langle 1-\sqrt\eta\rangle\le
 L_0:=\tfrac12[(1+2\epsilon)(d_1+d_2)+\epsilon+\epsilon^2+R_9].            \tag{15}
$$
这里 $1-\sqrt{(1-r)_+}\le(r+r^2)/2$ 对 $r\ge0$ 成立。

## 6. 在所选位置估计末窗的局部场

取 $f(s)=(s/h)^{7/4}$，$0\le s\le h$。令 $f_j=h^{-1}\int_0^h f^j ds$，于是
$$
 f_1=4/11,\quad f_2=2/9,\quad f_4=1/8,\quad w_2=h\int_0^h |f'|^2ds=49/40.
$$
对每个 $s$ 以及任何空间点 $r$，有
$$
 \eta_i p_i\le
 \frac{L^2}{4\epsilon}|U_s(r)|^2
       +L\sqrt{p_i}\,|U_s(r)-w_{i,s}| .                               \tag{16}
$$
事实上 $(1-r_i)\sqrt{p_i}\le L |w_{i,s}|$，对 $L\sqrt{p_i}|U_s|-\epsilon p_i$ 用配方即得。由 (16) 乘 $f(s)^2K_i X_s^2$ 并求和积分，
$$
 \frac1B\mathbb E_*\sum_{i\in S}\eta_i
       \int_0^h f(s)^2\!\!\int K_i X_s^2d\lambda\,ds\le Q ,
$$
其中
$$
\begin{aligned}
 D_1&=(3\cdot230\cdot4 M_*)^{1/4}
 \left(\frac{1-x+1/(4l M_*)}{2}\right)^{1/2}
 +(160 h (1-x)/C)^{1/4},\\
 Q&=\frac{h f_2 X_*x}{4\epsilon C}
               +\sqrt{3.55 G_* h f_4}\,D_1^2 .
\end{aligned}                                                          \tag{17}
$$
首项用格网平移平均和 (6)。第二项先对 (16) 的差与 $\sqrt{p_i}X_s^2$ 用 Cauchy，再用 (9) 和 (12)，得到 $\sqrt{3.55 G_*y\,h f_4 Z_3(w)}$。由 $y+w\le1-x$，
$y(w+1/(4lM_*))\le[(1-x+1/(4l M_*))/2]^2$，故 $[y Z_3(w)]^{1/4}\le D_1$。此处 $y,w$ 都是预算比例。

在已给定标记的路径表示中将 $X$ 换成 $X^0$，由 (11)、(8) 与三角不等式，
$$
 \frac1B\mathbb E_*\sum_{i\in S}\eta_i
       \int_0^h f(s)^2\|a_i X_s^0\|^2ds
 \le Q_0:=\left(\sqrt Q+\sqrt{3h f_2 Y_*/C}\right)^2 .                  \tag{18}
$$
这里 $\|a_i X^0\|^2=\int K_i (X^0)^2 d\lambda$。$\eta_i$ 是原倾斜轨道的泛函，并未假设它在给定标记后与噪声独立。

## 7. 原热噪声的有号重叠

给定 $t$、格网、标记与起点，$X^0$ 是用新 Brownian 运动 $\widehat W$ 驱动的原转移。令 $J_{h,s}^0$ 为原转移从 $s$ 到 $h$ 的实际切向矩阵，写
$$
 \Phi_{i,s}=(J_{h,s}^0)^T d_i,\qquad
 N_i=\int_0^h f'(s)a_i\cdot d\widehat W_s .
$$
逐路径有 $\Phi'=-Db(X_s^0)^T\Phi$、$\Phi_{i,h}=d_i$。由 (3) 取 $s=r=.065$ 得 $\|\Phi_{i,s}\|^2\le m_2$。另取 (3) 的参数 $.087,.0648$，则 $d(.087,.0648)\ge0$，且逐路径
$$
 \int_0^h [t_X\|X_s^0\Phi_{i,s}\|^2+
     t_A\|\Phi_{i,s}\nabla X_s^0\|^2]ds\le\tfrac12+\beta h m_2\le .501,
 \quad t_X=(1-4\cdot.087)/6,\quad t_A=(.087-.0648)/6 .                  \tag{19}
$$

条件 Brownian 分部积分，方向导数为 $\sqrt{2D}\int_0^h J_{h,s}^0 a_i f'(s)ds$，给
$$
 E[X_h^0(y_i)N_i]=\sqrt{2n}\,E\int_0^h f'(s)\langle a_i,\Phi_{i,s}\rangle ds .
$$
此式只对固定的条件标记使用，右边内部的路径积分记为 $B_i$。没有把 $\eta_i$ 放入分部积分。由条件二阶矩 $E N_i^2=w_2/h$，(13) 和 Cauchy 得
$$
 \langle B_i\rangle\le
 T_1:=(\sqrt{X_*x}+\sqrt{8.01Y_*})
             \sqrt{\frac{w_2}{2\cdot4.18\, h C q_0}} .                  \tag{20}
$$

现在使用 $\Phi$ 的**逐路径**常微分方程。由 $|B_i|\le\sqrt{m_2}$，
$$
 \rho-B_i\le (1+\sqrt{m_2})(1-\sqrt{\eta_i})
    +\sqrt{\eta_i}\int_0^h f(s)
       |\langle Db(X_s^0)a_i,\Phi_{i,s}\rangle|ds .
$$
线性项至多 $9\sqrt{m_2}\, h f_1$，因为 $0\le K\le1$。三次项以 $\|X_s^0\Phi\|\|X_s^0a_i\|/6$ 支付，主动项以 $2a\|\Phi\nabla X_s^0\|\|\nabla a_i\|$ 支付。对两项共同使用 (19)、(18)、(8)，得到标记平均上界
$$
 T_2:=\sqrt{.501\left[\frac{Q_0}{36t_X q_0}
                   +\frac{.39\cdot.334\, h f_2}{t_A}\right]} .
$$
因此由 (15) 和 (20)，必有
$$
 .836\le \rho\le T_1+T_2+(1+\sqrt{m_2})L_0+9\sqrt{m_2}\, h f_1 .          \tag{21}
$$

## 8. 有理数核验和区间跨越

所有上界在 $C\ge1800$ 均以 $C=1800$ 最坏。特别地，$d_2$ 中显式的 $C$ 幂相消后为 $C^{-1/4}$。[核验脚本](check_explicit.py)将 $x\in[0,1]$ 等分为 300 个闭区间，分别用右端上包 $x$，左端上包 $1-x$。全部平方根、四次根、三次根向上取整，指数用带界余项有理数计算。式 (21) 的右端在每段都小于 $.819$，与下界矛盾。这排除了 (2)。

固定盒的最优常数有限而连续，见[跨越证明](CONTINUE_ZH.md)。因此 $\beta=0$ 时 $C<1800$，在 $\beta\le 1/6000$ 若第一次达到 1800，则 $\beta C\le.30$，与刚证明的结论矛盾。由此得 (1)。相应的红外连续性和第一壳结论见[结构因子证明](IR_ZH.md)。这里没有把显式非临界窗的端点解释为临界位置。
