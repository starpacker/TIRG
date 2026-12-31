# 原 M1 条件投影可以任意窄，R64 的条件杀灭底本质下确界为零

**结果。** 取原球截断、零外场、$a=.18\sqrt3$、$-.234\le\tau\le0$、任意固定有限 $R\ge60$。在任一物理点，把点值对应的单位向量记为 $e$，$Y=\sqrt V\langle e,X\rangle$，$Z=X-\langle e,X\rangle e$，$n=N/V$，故点值为 $\sqrt n\,Y$。条件概率始终取真实稳态。对任意固定 $g,\gamma>0$，定义
$$
\lambda(Z)=\inf_{E[f^2\mid Z]=1} E[g|\partial_Y f|^2+\gamma nY^2f^2\mid Z].
$$
这包含 R64 的取值。则
$$
\boxed{\quad \operatorname*{ess\,inf}_{Z}\lambda(Z)=0,\qquad
 e^{-C_R/\epsilon^2}\ \le\ \Pr(\lambda(Z)\le\epsilon)\ \le\ e^{-c_R/\epsilon^2}\quad} \tag{1}
$$
对充分小 $\epsilon>0$ 成立。常数依赖固定盒，可依赖给定系数，均无体积一致性声称。零模也有同样结果。甚至可以同时使任意 $m$ 个不同点值（$3m\le R$），或者整个 $|k|\le1/4$ 的物理 Fourier 块，在给定全部正交余场后集中到零。以下给出高余场条件分布的高斯极限与校准方法。

因此，**先固定正交余场，再对每个条件分布求一维杀灭底，最后取本质下确界**，这条路线在真实模型中不能支付任何正的固定负质量。定理没有否定完整向量 Bochner 形式的正性。选择这些条件事件要在正交余场上付出导数代价，末节单独给出该代价。纯解析，不新增模型积分，不使用确认集。与 R108 的全局指数矩相容。

## 1. 从原非平衡稳态得到尾部势和有界余因子

空间内积归一。把有限维保留空间当作实欧氏空间，$r=\|X\|$，$w=(1+r^2)^{1/2}$，$D=1/V$，
$$
 U_4=\int X^4/72,\qquad A=\partial U_4=PX^3/18,\qquad b=-A+B+C,
 \qquad B=aP|\nabla X|^2,\quad C=-9KX-\tau X.
$$
$\partial$ 为场坐标微分。$b$ 中的球形投影 $P$ 不变。固定 $R$ 时
$$
 c_R r^2 I\le \partial A(X)\le C_R r^2 I. \tag{2}
$$
因为 $\langle v,\partial A(X)v\rangle=\int X^2v^2/6$，两个非零三角多项式的乘积不能恒零，再对两个有限维单位球面用紧性。原扩散全椭圆且径向四次耗散，其真实稳态有光滑正密度 $p$ 和所有多项式矩。后者也可由 $L(1+r^2)^m$ 在充分大球外的最高负项逐阶得到。

要证明存在光滑 $H$ 及 $h$ 满足
$$
 \begin{aligned}
 p(X)&=h(X)e^{-H(X)/D},\\
 c_R\le h&\le C_R,\qquad |\partial\log h|\le C_R,\\
 H&=U_4+O_R(w^3),\quad
 \partial H=A+O_R(w^2),\quad
 \partial^2H=\partial A+O_R(w).
 \end{aligned} \tag{3}
$$
这里 $H$ 包含真实主动漂移的修正。直接用平衡四次势代替真实稳态会遗漏 $O_R(r^2)$ 的横向力，足以使所需零中心偏离常数量级。

### 1.1 有限时间输运估计

设向量场 $J$ 光滑，$J=A+O_R(w^2)$，$\partial J=\partial A+O_R(w)$，各 $k\ge2$ 有 $|\partial^kJ|\le C_{R,k}w^{(3-k)_+}$。记
$$
 \dot\Phi_s=-J(\Phi_s),\quad \Phi_0=X,\qquad T_J F=\int_0^1 F(\Phi_s)\,ds.
$$
则 $J\cdot\partial T_J F=F-F\circ\Phi_1$。若 $d\in\{5,4,2\}$ 且对所有 $k\ge0$ 有
$|\partial^k F|\le C_{R,k}w^{\max(d-k,2)}$，则
$$
 |T_J F|\le
 \begin{cases} C_R w^{d-2}&d>2,\\ C_R\log(2+w)&d=2,\end{cases}
 \quad |\partial^k T_JF|\le C_{R,k} w^{(d-k-2)_+}\quad(k\ge1). \tag{4}
$$

证明如下，常数省去下标。记 $w_s=w(\Phi_s)$，$q_s=1+s w_0^2$。径向不等式 $-C w_s^3\le\dot w_s\le-c w_s^3+C w_s$ 给 $w_s\asymp w_0/\sqrt{q_s}$（$0\le s\le1$）。由 (2)，$\operatorname{sym}\partial J\ge c w^2 I-CI$，所以从 $u$ 到 $s$ 的线性化流范数至多 $C(q_s/q_u)^{-\delta}$，其中 $\delta>0$ 可固定得足够小。特别地对每个 $k\ge1$，
$$
 |\partial^k\Phi_s|\le C_k w_s^{-\min(k-1,2)}q_s^{-\delta}. \tag{5}
$$
一阶已证。高阶变分方程每个非齐次项是 $\partial^\ell J$ 乘 $\ell\ge2$ 个低阶变分，其中阶数和为 $k$。若 $k=2$，该项上界为 $C w_u q_u^{-2\delta}$。若 $k\ge3$，则上界为 $C_k q_u^{-2\delta}$，因为 $\ell=2$ 时至少一个变分阶数大于一，恰能吸收 $w_u$。用线性化流积分，结合 $\int_0^s w_u du\le C/w_s$、$s\le C/w_s^2$ 即得 (5)。

复合求导中 $\partial^\ell F$ 配上总阶 $k$ 的 $\ell$ 个变分，至少得到 $w_s^{-\min(k-\ell,2)}q_s^{-\delta}$。因 $d\le5$ 且 $\ell\ge1$，乘积上界为 $C_k w_s^{\max(d-k,2)}q_s^{-\delta}$。代入 $w_s\asymp w_0/\sqrt{q_s}$ 求积分即得 (4)，临界幂 2 由 $q_s^{-\delta}$ 消除对数。零阶直接积分。特别地 $\Phi_1$ 的值落在有界集且各阶导数有界。

### 1.2 三次修正和 Fokker–Planck 比较

写 $L=b\cdot\partial+D\Delta_X$。对光滑 $H$，
$$
 \mathscr R(H)=\partial H\cdot(b+\partial H)-D(\operatorname{div}b+\Delta_XH),
 \qquad L^*e^{-H/D}=D^{-1}\mathscr R(H)e^{-H/D}.
$$
取 $H_0=U_4$，逐次令 $J_i=b+2\partial H_i$，$f_i=\mathscr R(H_i)$，
$$
 q_i=-T_{J_i}f_i,\qquad H_{i+1}=H_i+q_i,\qquad
 f_{i+1}= f_i\circ\Phi^{(i)}_1+|\partial q_i|^2-D\Delta_X q_i. \tag{6}
$$
最后一个等号来自输运恒等式，$\Phi^{(i)}$ 用 $J_i$ 构造。不是用平衡分布作假设。

$f_0=A\cdot(B+C)-D\operatorname{div}(B+C)$ 是至多五次的多项式，按 (4) 的 $d=5$ 得 $\partial^k q_0=O_R(w^{(3-k)_+})$。由 (6)，$|\partial^k f_1|\le C_{R,k}w^{\max(4-k,2)}$。再按 $d=4$ 得 $\partial^k q_1=O_R(w^{(2-k)_+})$，因此 $|\partial^k f_2|\le C_{R,k}w^2$。最后按 $d=2$ 得 $q_2=O_R(\log(2+w))$，所有正阶导数有界。每一步的 $J_i$ 满足 1.1 节的假设。于是 $H=H_3$ 满足 (3) 中势和导数的估计，$f_3$ 有界。

取 $l=1-w^{-2}$，$J_3\cdot\partial l=2X\cdot J_3/w^4$ 在充分大球外有正下界，而 $\partial l,\Delta_X l$ 趋零。故可先固定足够大的 $M$，再选足够大的球，使 $\mathscr R(H+Ml)>0$、$\mathscr R(H-Ml)<0$ 在球外成立。令 $p_\pm=e^{-(H\pm Ml)/D}$，在球内用正性与紧性选取 $c p_+\le p\le C p_-$。该比较也在球外成立。确实，分别取 $u=c p_+-p$ 与 $u=p-C p_-$，在 $u>0$ 区上 $L^*u>0$。由正部的凸逼近有分布不等式 $L^*u_+\ge\mathbf1_{u>0}L^*u$。用半径趋于无穷的光滑截断积分，左侧趋零，因为 $u_+$ 的各阶矩有限且 $b$ 是三次多项式。右侧严格正区域只能为空。由于 $l$ 有界，得到 (3) 中 $h$ 的双侧界。

最后，$h$ 满足 $(D\Delta_X-J_3\cdot\partial)h=-f_3 h/D$。记这个辅助扩散的半群为 $P_s^J$，则
$$
 h=P_1^J h+\int_0^1 P_s^J(f_3h/D)\,ds.
$$
等式由停时 Itô 和 $h,f_3$ 有界推出。因 $\operatorname{sym}\partial J_3\ge-CI$，辅助流的一阶导数 $U_t$ 满足 $\|U_t\|\le e^{Ct}$。对任意有界光滑测试 $F$，
$$
 \partial_v P_s^J F=E\left[F(X_s)\frac1{s\sqrt{2D}}\int_0^s U_t v\cdot dW_t\right],
 \qquad |\partial_v P_s^J F|\le e^{Cs}(2Ds)^{-1/2}\|F\|_\infty\|v\|.
$$
这里 $X_s$ 只在此公式中表示辅助流。取适应噪声方向 $U_t v/(s\sqrt{2D})$，变分解在时刻 $t$ 为 $(t/s)U_t v$，故由高斯分部得等号。先取紧支撑光滑测试，截断极限保留 Lipschitz 界。积分 $s^{-1/2}$ 即得 $h$ 的全局 Lipschitz 界，结合正下界便证完 (3)。

## 2. 真实条件分布的横向高斯极限

令 $S$ 是保留空间的非零真子空间，$\Pi$ 为其正交投影。假设有 $v\ne0$ 满足
$$
 v\in S^\perp,\qquad \Pi A(v)=0,\qquad
 T=\Pi\partial A(v)|_{S^\perp}:S^\perp\longrightarrow S\ \text{满射}. \tag{7}
$$
则可选择 $z_t=t v+O_R(1)\in S^\perp$，使
$$
 \left. t\Pi X\ \right|_{(I-\Pi)X=z_t}
 \longrightarrow \mathcal N_S\left(0,\ D(\Pi\partial A(v)|_S)^{-1}\right). \tag{8}
$$
收敛对密度的 $L^1$ 及所有固定阶矩成立。记 $T^+$ 为 $T$ 的任意线性右逆。由 (3) 与 (7)，
$$
 F_t(q)=t^{-2}\Pi\partial H(tv+T^+q),\qquad
 F_t(0)=O_R(1),\qquad \partial F_t(q)=I+O_R((1+|q|)/t)
$$
在任何固定有界球上一致成立。取半径大于 $2\sup_{t\ge1}|F_t(0)|+1$ 的固定球，则 $q\mapsto q-F_t(q)$ 对充分大的 $t$ 自映并压缩。取其不动点 $q_t$，即有 $z_t=tv+T^+q_t$、$\Pi\partial H(z_t)=0$。

给定余场 $z_t$ 后，变量 $\eta=t\Pi X$ 的条件密度正比于
$$
 \frac{h(z_t+\eta/t)}{h(z_t)}
 \exp\left(-[H(z_t+\eta/t)-H(z_t)]/D\right).
$$
对固定 $\eta$，第一因子趋于 1，方括号趋于 $\langle\eta,\partial A(v)\eta\rangle/2$。在整个切片上 $\|z_t+\eta/t\|\ge\|z_t\|\asymp_R t$，故由 (2)–(3) 此密度在归一前受 $C_R\exp(-c_R|\eta|^2)$ 控制。这证明 (8)。若将 $z_t$ 改为任意 $z\in S^\perp$、$\|z-z_t\|\le t^{-1}$，则 $|\Pi\partial H(z)|\le C_R t$，额外指数因子至多为 $e^{C_R|\eta|}$，在 $|\eta|\le1$ 内归一前密度仍一致有正下界。因此
$$
 \sup_{\|z-z_t\|\le t^{-1}} E[\|\Pi X\|^2\mid (I-\Pi)X=z]\le C_R/t^2. \tag{9}
$$
这保证了结论发生在正概率事件上，避免依赖正则条件概率在单个零测点上的取值。

### 2.1 适用的实际投影

**点值块。** 给定不同点 $y_1,\dots,y_m$，$3m\le R$。令 $S$ 为点值再生向量的张成空间。在物理周期 $2\pi R$ 记号下取 $v(r)=\prod_{j=1}^m\sin((r_1-y_{j,1})/R)$。即使有重复的第一坐标，乘积也非零。$v,v^3$ 均保留且在各点为零，因此满足 (7) 前两项。若 $u\in S$ 且 $\partial A(v)u=P(v^2u)/6\in S$，则对任意整数频率半径不超过 $m-1$ 的三角多项式 $p_0$，
$$
 \langle p_0,\partial A(v)u\rangle=\langle v^2p_0,u\rangle/6=0.
$$
因为 $v^2p_0$ 仍在保留空间且在各点为零。上述低频多项式已能插值 $m$ 点的任意取值。对每个目标点，与每个其他点选一个能区分二者的坐标，并将相应 $e^{i r_j/R}$ 减去该其他点的值，所得 $m-1$ 个因子相乘后归一，再取实部即可。因此 $\partial A(v)u=0$，由 (2) 有 $u=0$。这正是 $T^*$ 单射，从而 $T$ 满射。点值单位方向对应 $m=1$。

**低 Fourier 块。** 可取整个 $|k|\le1/4$ 的物理频率球或其中任意非零线性子空间 $S$，含零模。取 $j=\lfloor R/3\rfloor$，$v(r)=\sin(jr_1/R)$。因 $j>R/4$，$v,v^3$ 的保留频率都在该球外。$v^2u$ 的两份非零移频为 $\pm2j$，对任意非零 $u\in S$，两份均完整保留且与原球及相互不交，使用 $2j+R/4\le R$ 及 $2j>R/2$。故 $P(v^2u)\notin S$，再次得到 (7)。

两者皆保留了原物理截断和实际噪声。块结果只表明块中的观测可任意窄。含余场本身的势能，不能用块中坐标平方代替。

## 3. 一维底的匹配尾界

回到开头的一维投影。由 (9) 在所述余场球上取常数测试 $f=1$ 即得 $\lambda(z)\le C_R/t^2$。若只允许紧支撑测试，可由截断逼近。真实密度由 (3) 具有下界 $c_R e^{-C_R w^4}$。余场球连同 $|\Pi X|\le1/t$ 的体积为固定常数乘 $t^{-N}$，故其概率至少 $e^{-C_R' t^4}$。取 $t\asymp_R\epsilon^{-1/2}$ 即得 (1) 左侧。

反向，对每个余场 $z$ 有
$$
 \lambda(z)\ge c_R/(1+\|z\|^2). \tag{10}
$$
证明时先用该切片参考权重 $\nu_z(dY)\propto e^{-H(z+\sqrt D Y e)/D} dY$。它与真实条件概率的密度比上、下有固定正常数界，来自 (3) 的 $h$。记 $U(Y)=H(z+\sqrt D Y e)/D$，则 $|U''|\le C_R(1+\|z\|^2+Y^2)$。在 $\nu_z$ 下取 $E f^2=1$，$d=\|f'\|_2,\ b_*=\|Yf\|_2$，分部得
$$
 \|U'f\|_2^2=E[U''f^2]+2E[U'ff']
 \le C_R(1+\|z\|^2+b_*^2)+2d\|U'f\|_2,
 \qquad 1\le b_*(\|U'f\|_2+2d).
$$
若 $b_*^2+d^2\ge1$ 已充分，否则上式给 $1\le C_R b_*(1+\|z\|^2)^{1/2}$。取下确界并用双侧密度比得 (10)。光滑紧支撑函数的结论可用截断及局部光滑化传给形式域。由于 (3) 也给真实上尾 $\Pr(\|X\|>t)\le e^{-c_Rt^4}$ 对充分大 $t$ 成立，(10) 推出 (1) 右侧。可用可数稠密紧支撑试探定义可测的 $\lambda$。

作为附带结论，真实 $Y\mid Z$ 的 Fisher 信息 $I(Z)$ 满足 $\Pr(I>u)=\exp[-\Theta_R(u^2)]$ 在 $u\to\infty$ 时成立。下界由 (9) 和条件 Cramér–Rao 给出。上界需要控制条件 $Y^2$。由 (3)，对所有 $z$，条件分母在 $|Y|\le1$ 上的积分至少为 $c_R e^{-C_R(1+\|z\|)^4}$。而 $|Y|>M_R(1+\|z\|)$ 的条件分子以 $C_R e^{-c_R |Y|^4}$ 控制，选 $M_R$ 足够大即得 $E[Y^2\mid z]\le C_R(1+\|z\|^2)$。在参考权重下同理。前一分部估计取 $f=1$ 后，结合 $|\partial\log h|\le C_R$ 及双侧密度比，便有 $I(z)\le C_R(1+\|z\|^2)$，再用四次尾即可。这给出固定盒的尖锐对数尾阶，与体积一致的弱二阶界用途不同。

## 4. 为什么这不是完整向量反例

真实全场导数不能在这组余场上免费局域化。对任意标量测试 $f$，存在固定盒常数，使
$$
 E_\mu[\|X\|^6 |f|^2]\le C_R E_\mu[|\partial f|^2+|f|^2]. \tag{11}
$$
确实，仍用可比的全场参考权重 $e^{-H/D}$，记 $U=H/D$。由 (2)–(3)，$|\partial U|^2\ge c_R r^6-C_R$，$|\Delta_X U|\le C_R(1+r^2)$。作与第 3 节相同的向量分部，得 $E[|\partial U|^2f^2]\le2E[|\Delta_X U| f^2]+4E|\partial f|^2$，吸收低次项并换回真实权重即证。逐分量同样适用。

因此若归一化全向量 $u$ 仅支持在 $\lambda(Z)\le\epsilon$ 的余场上，则由 (10)–(11)
$$
 D E_\mu\|\partial u\|_{\rm HS}^2\ge c_R\epsilon^{-3}-C_R.
$$
更一般地，若全导数费用一致有界，落在该事件上的平方质量为 $O_R(\epsilon^3)$。所以这里排除的是条件分解后丢弃余场导数、再取逐片统一下界的方法。没有构造原完整 Bochner 形式的负试探，没有排除热力学极限的统一正值。上述定理也未对固定 $\tau=-.15625,-.234$ 作临界判定。

同目录 check_conditional.py 核对输运阶数、残差符号、格点不等式及有限 Fourier 多项式例子，仅作确定性代数复核。
