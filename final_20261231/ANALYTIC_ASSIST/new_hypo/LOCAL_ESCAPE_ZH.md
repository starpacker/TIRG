# 固定物理体积的局域分支不能维持发散的灵敏度

**结论**　在原 M1 全深窗 $0\le\beta\le.234$ 内，若真实稳态某个实 Fourier 坐标的易感度发散，则在原半群的两解反射表示中，必须出现任意长的终端时间段，同时满足以下两件事。

* 沿段平均，单位割线方向在任一固定物理体积上的平方质量趋零。允许每时每刻根据完整路径重新选取最有利的区域，区域可以不连通。
* 同一段内，真实主动与非线性联合耗散率不超过 $\beta+o(1)$。

精确地，对于任意固定的两项容差，这两条同时成立的终段能占整个观察时间的固定正比例。缺少这种终段的路径对半群的空间 Lipschitz 增益合计至多指数小，且所有常数与盒长无关。这给出了直接定义在原模型上的排除定理。所用方向是两条原边缘动力学之间的反射割线，**没有声称同噪原切向逐路径必须去局域**。仍须判定能够绕开局域排除的扩展方向上，第二件事是否可能。

## 1. 相遇前的一维方程

沿用[有号变分](SIGNED_PATH_ZH.md)第 1 节模型和实空间度量，取 $s=.12,\ G=I-sK,\ M=G^{-1}$。空间平均为 $dy$，物理体积度量用 $d\Lambda=Vdy$，$V=R^3$。对充分大的 $R$ 有 $N/V\le4.4$，$N$ 为实维数。设从任意 $x\ne y$ 出发
$$
 dX=b(X)dt+\sqrt{2/V}\,dW,\qquad
 dY=b(Y)dt+\sqrt{2/V}\,(I-2u u^T)dW,\qquad
 u=(X-Y)/\|X-Y\|.
$$
到相遇时 $\tau$ 为止，之后令 $Y=X$。这是两个真实边缘。正交噪声变换保持 Brownian 律，有限盒系数在相遇前局部 Lipschitz，径向耗散给出不爆炸，在接近相遇的停时上由有界扩散与局部有界漂移可连续拼接。

令
$$
 r=\sqrt V\|X-Y\|_M,\qquad n=(X-Y)/\|X-Y\|_M,\qquad w=Mn,
 \qquad q=\frac1V\int |n|^4dy .
$$
则 $\|n\|_M=\|w\|_G=1,\ 1-s\le\|n\|^2\le1,\ 0\le q\le q_*=4.4$，末项用点值算子范数 $\sqrt N$。相遇后 $r,q$ 都设为零。令 $Z_\theta=Y+\theta(X-Y)$，相遇前定义
$$
 B=\beta-\int_0^1\langle w,J(Z_\theta)n\rangle\,d\theta .
$$
完整保留[有号变分](SIGNED_PATH_ZH.md)式 (1) 三项。由于相对噪声平行于割线，径向 Itô 二阶校正为零。记 $dB^0=u\cdot dW$，则
$$
 dr=(\beta-B)r\,dt+\sigma dB^0,\qquad
 \sigma^2=\frac8{\|n\|^2}\in[8,8/(1-s)].                         \tag{1}
$$
相遇后漂移和扩散均停止。由[主线 R153](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)的完整配方，记 $\bar X=(X+Y)/2$，有
$$
 B\ge (9-6a^2/s)\langle w,GKw\rangle
 +\frac{1-4s}{6}\|\bar X w\|^2+\kappa\, q r^2,\qquad
 \kappa=\frac{1-4s}{72}\frac{(1-3s)^2}{(1+3s)^4}>0 .              \tag{2}
$$
确实，割线上平均的平方为 $\bar X^2+(X-Y)^2/12$。带宽给
$\langle n,w^3\rangle=\|w\|_4^4-3s\|w\nabla w\|^2\ge (1-3s)\|w\|_4^4$
及 $\|n\|_4\le(1+3s)\|w\|_4$，前者用 $w^2$ 带宽 2，后者用逐坐标三角多项式的 Bernstein 不等式。由 Cauchy 下包 $\|nw\|^2$ 得式 (2)。后文只用 $B\ge\kappa q r^2$。


## 2. 经常局域的割线难以存活

记 $b_*=.234$，固定 $\gamma>b_*$，并置
$$
 S(r)=\int_0^r e^{-\gamma z^2/8}dz,\qquad
 h_\theta(r)=S(r)^{1-\theta}r^\theta,\quad 0<\theta<1 .
$$
两者在零点延拓为零，$h_\theta(r)\le r$ 且 $h_\theta(r)\ge c_\theta\min(1,r)$。以 $\mathscr L$ 表示 (1) 的瞬时漂移算子。直接对几何平均微分，二阶项会多出一个非正的对数导数差平方，故
$$
 \frac{\mathscr L h_\theta}{h_\theta}
 \le(1-\theta)\frac{\mathscr L S}{S}+\theta\frac{\mathscr L r}{r}
 \le \theta b_* -A_\theta q ,
$$
$$
 A_\theta=\inf_{r>0}\left[
 (1-\theta)\frac{\gamma-b_*}{q_*}\frac{r S'(r)}{S(r)}
 +\theta\kappa r^2\right],\qquad A_\theta/\theta\longrightarrow\infty
 \quad(\theta\downarrow0).
$$
这里用 $4S''=-\gamma r S'$ 与 (2)。最后的发散由先取 $r$ 足够大用第二项、再在剩余紧集用第一项即得，其中 $rS'/S$ 在零点连续延拓为 1。这一步同时利用了小距离相遇与大距离四次耗散。非负局部上鞅经停时和 Fatou 给
$$
 E\left[h_\theta(r_t)\exp\!\left(A_\theta\int_0^t q\,du-\theta b_*t\right)\right]\le r_0 .       \tag{3}
$$

对任意确定时刻 $v$，有
$$
 \Pr(\tau>v+1\mid\mathcal F_v)\le C\min(1,r_v).                     \tag{4}
$$
在随后一单位时间，$e^{-b_* z}r_{v+z}$ 在相遇前至多为 $r_v$ 加一个连续鞅，其二次变差速度至少 $8e^{-2b_*z}$。将鞅在相遇后用同一下界速度延续，生存要求相应的一维 Brownian 运动在时间 $8\int_0^1 e^{-2b_*z}dz$ 之前没有到达 $-r_v$。由反射原理即得 (4)，不需 $\sigma$ 与噪声独立。

给定 $\delta>0$，选 $\theta$ 使 $\lambda=A_\theta\delta-\theta b_*>0$。在时刻 $t-1$ 使用 (4) 和 (3)，最后一单位的 $q$ 积分至多 $q_*$，故
$$
 \Pr\left(\tau>t,\ \int_0^t q\,du\ge\delta t\right)
 \le C_\delta r_0 e^{-\lambda t}\qquad(t\ge1).                    \tag{5}
$$
这里没有从存活概率直接推断一阶矩。尚须排除稀少的大距离轨道。

## 3. 每个局域时间块都重置距离矩

设 $1\le L\le2$。在 $[v,v+L]$ 上称 $\int_v^{v+L}q\,du\ge\delta L$ 为事件 $R_v$。则对 $v\ge1$ 有
$$
 E[r_{v+L}^2{\bf1}_{R_v}]\le C_\delta r_0 .                          \tag{6}
$$
证明时令 $z_u=e^{-b_*u}r_{v+u}$，$H_u$ 为其从零起的鞅增量，$H^*=\sup_{[0,L]}|H_u|$。由 (2)，在存活路径上
$$
 (z_u-H_u)'\le-\kappa q_{v+u} z_u^3
 \le-\kappa q_{v+u}(z_u-H_u-H^*)_+^3.
$$
这是逐路径的绝对连续比较，不将 $H^*$ 当作适应过程。故在 $R_v$ 上 $z_L\le 2H^*+(2\kappa\delta L)^{-1/2}$，相遇后终值为零也满足。条件鞅最大不等式与 $\sigma$ 有界给条件二矩上界 $C_\delta{\bf1}_{\tau>v}$，再用 (4) 即得 (6)。同理由 Cauchy 有 $E[r_{v+L}{\bf1}_{R_v}]\le C_\delta r_0$。后一条即使在 $v=0$ 也由 $E r_L\le e^{b_*L}r_0$ 成立。

再记任意 $0\le v\le t$ 上
$$
 E\left[r_t\exp\!\left(\int_v^t (B-\beta)\,du\right)\mid\mathcal F_v\right]\le r_v,\qquad
 E[r_t^2\mid\mathcal F_v]\le C e^{2b_*(t-v)}(r_v^2+{\bf1}_{\tau>v}).       \tag{7}
$$
相遇后定义 $B=0$。前式是 (1) 的非负局部鞅，后式由平方 Itô 和 Gronwall 得到。


## 4. 联合终段排除定理

给定 $\delta,\epsilon>0$，取 $0<\eta<1/2$ 使 $b_*\eta<\lambda/4$。将 $[0,t]$ 分成 $\lfloor t\rfloor$ 个等长块，每块长 $L\in[1,2]$。令 $\mathcal D_t$ 为存活至 $t$ 且存在整块组成的终段 $I=[v,t]$，满足
$$
 |I|\ge\eta t,\qquad \fint_I q\le\delta,\qquad
 \fint_I B\le\beta+\epsilon .                                     \tag{8}
$$
则存在与体积、质量、初态无关的 $C,c>0$，使充分大 $t$ 有
$$
 \boxed{\quad E[r_t{\bf1}_{\mathcal D_t^c}]\le C r_0 e^{-ct}.\quad}   \tag{9}
$$

证明分为三种情形。

* 若全段 $q$ 均值至多 $\delta$，在 $\mathcal D_t$ 外存活意味全段 $B$ 均值超过 $\beta+\epsilon$，由 (7) 第一式至多贡献 $r_0e^{-\epsilon t}$。
* 若全段 $q$ 均值较大，且某个事件 $R_v$ 在末端 $t-(v+L)<\eta t$ 的块上发生，则每个这样的 $v$ 满足 $v\ge1$。由 (6)、(4)、(7) 第二式有 $E[r_t^2{\bf1}_{R_v}]\le C_\delta r_0 e^{2b_*\eta t}$。与 (5) 合用 Cauchy 得到每块至多贡献 $C_\delta r_0 e^{-\lambda t/4}$。
* 其余情况全段 $q$ 均值较大，至少有一块发生 $R_v$。取最后一次的块，其后终段长至少 $\eta t$ 且 $q$ 均值至多 $\delta$。若存活而不在 $\mathcal D_t$ 中，这段 $B$ 均值必超过 $\beta+\epsilon$。对每个可能的 $v$，只保留 $R_v$ 和随后的 $B$ 大偏差这两个条件，丢弃“最后一次”的非适应选择。由 (7) 第一式，贡献至多 $e^{-\epsilon\eta t}E[r_{v+L}{\bf1}_{R_v}]\le C_\delta r_0e^{-\epsilon\eta t}$。

候选块数至多 $t$，求和后缩小指数即得 (9)。

## 5. 对原稳态发散的无条件推论

任意全局 Lipschitz 函数 $f$ 满足
$$
 \left|P_t f(x)-P_t f(y)
 -E[(f(X_t)-f(Y_t)){\bf1}_{\mathcal D_t}]\right|
 \le C\,{\rm Lip}(f)\|x-y\|_M e^{-ct}.                           \tag{10}
$$
直接用两个真实边缘和 (9)。注意 (10) 保留了事件内的有号期望。对线性 $f(X)=\langle e,X\rangle$、$\|e\|=1$，若 $\chi_e$ 在某序列发散，则对每个固定 $\delta,\epsilon$，事件内这一项的差商在初态稳态平方平均后不可能有统一的时间可积上包。具体地，对 $\|\partial P_t f(x)\|_G>0$ 选择 $v_t(x)=G\partial P_t f(x)/\|\partial P_t f(x)\|_G$，其余任取 $M$ 单位向量。令 $y=x-hv_t(x)$，取
$$
 U_t(x)=\limsup_{h\downarrow0}\frac1h
 \left|E[(f(X_t)-f(Y_t)){\bf1}_{\mathcal D_t}]\right|
$$
（只沿 $h=1/j$ 即可）。则 $\|\partial P_t f(x)\|_G\le U_t(x)+Ce^{-ct}$。由 (1) 又有 $U_t(x)\le e^{b_*t}$。故沿上述发散族 $\int_{T}^\infty E_\mu U_t^2\,dt$ 对每个固定 $T$ 亦发散，见[易感度表示](SIGNED_PATH_ZH.md)式 (2)。

最后，对任一固定物理体积 $m<\infty$，每时允许选择任意位置和形状 $\Omega_u$，只要 $\Lambda(\Omega_u)\le m$。在 (8) 的终段
$$
 \fint_I\sup_{\Lambda(\Omega)\le m}
 \frac{\int_{\Omega}|n_u|^2dy}{\int|n_u|^2dy}\,du
 \le\frac{\sqrt{m\delta}}{1-s}.                                \tag{11}
$$
这只是 Cauchy 与 $\|n_u\|^2\ge1-s$。从发散族逐次取 $\delta,\epsilon\downarrow0$ 和足够大的 $t$ 使 $\eta t\to\infty$，即得开头结论。全程始终在有限物理体积内局域的割线，以及虽曾扩散却在所有长终段频繁重回局域的割线，都不能单独产生发散。

(11) 不要求方向在全集上接近常数，仍允许在趋于无穷但次广延的体积上活动。证明没有用新物理积分、确认集或任何深窗平衡分布假设。

