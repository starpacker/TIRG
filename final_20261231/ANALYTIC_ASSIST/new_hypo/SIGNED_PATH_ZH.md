# 真稳态灵敏度的有号路径变分式

**结论**　原 M1 任一有限盒的灵敏度有带符号约束的精确路径变分式。初态和途中噪声的熵系数不同。即使末端投影有正负抵消，首次碰零的正鞅倾斜仍能取到上确界。去掉符号约束只剩上界。若沿任一族出现易感度发散，必有长时的因果噪声控制、无附加控制的前向切向，同时满足式 (8) 的联合预算。该预算在 $\beta=-\tau=.15625,.234$ 尚未排除。

## 1. 原方程

空间平均记为 $dy$，实 Fourier 带宽 $|k|\le1$，正交投影 $P$。$V=R^3,\ D=1/V,\ K=-\Delta$，$a=.18\sqrt3$。$\mu$ 为零场真实稳态，$P_t$ 为原半群，
$$
 dX=b(X)dt+\sqrt{2D}\,dW,\qquad
 b=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\qquad J=Db .
$$
$\partial$ 表示场坐标导数，$\nabla$ 表示空间导数。初态 $x$ 给定时原噪声律记为 $\mathbb P_x$。取实单位方向 $e$，$f(X)=\langle e,X\rangle$，可取零模或第一壳实坐标。

取 $.0648<s<1/4$，$G=I-sK,\ M=G^{-1}$。给定 $\|v_0\|_M=1$，沿原路径求
$$
 \dot v_r=J(X_r)v_r,\quad n_r=v_r/\|v_r\|_M,\qquad
 \lambda_r=\langle Mn_r,J(X_r)n_r\rangle .
$$
故 $\|v_t\|_M=\exp(\int_0^t\lambda_r dr)$，线性流在每条有限时间路径上可逆。取 $w_r=Mn_r$。由[主线 R153](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)第一式，$\lambda_r\le\beta$。精确地
$$
 \beta-\lambda_r=
 9\langle w_r,K G w_r\rangle
 +\tfrac16\langle X_r w_r,X_r G w_r\rangle
 -2a\langle w_r\nabla X_r,\nabla G w_r\rangle=:B_r.               \tag{1}
$$

令 $A_t=E_\mu\|\partial P_t f\|_G^2,\ \chi_e=V\operatorname{Var}_\mu f$。稳态不变性和扩散平方公式给出
$$
 \frac{1-s}{2}\chi_e\le \int_0^\infty A_t\,dt\le\frac12\chi_e.       \tag{2}
$$
这里用了每个固定盒中心化半群趋零，见[有限盒证明](../moving_static/CONTINUE_ZH.md)，没有预设体积一致的深窗谱隙。若令 $G=M=I$，下文 (3)–(7) 仍成立且 (2) 取等。欧氏范数的有限时流上界由与上述度量等价给出，非负耗散论证则用原来范围的 $s$。


## 2. 有号末端与正鞅

固定 $t,x$，允许根据 $t,x$ 选择初向量。设
$$
 u_r=\partial P_{t-r}f(X_r),\quad
 m_r=\langle u_r,v_r\rangle=E_{\mathbb P_x}[\langle e,v_t\rangle\mid\mathcal F_r].
$$
末项由流的链式法则与 Markov 性得到。$\lambda\le\beta$ 保证有界。对反向方程求导时，$J^Tu$ 恰被前向切向抵消，所以
$$
 dm_r=\sqrt{2D}\,[\partial^2 P_{t-r}f(X_r)v_r]\cdot dW_r .            \tag{3}
$$
可先在有界区域应用 Itô 再去停时。有限时一阶流有上述统一界，二阶流由变分公式及多项式矩控制。

若 $m_0>0$，定义 $\tau=\inf\{r\in[0,t]:m_r=0\}$，空集取无穷。令 $A=\{\tau>t\}$，$Y=\langle e,v_t\rangle$。连续非负停鞅 $m_{r\wedge\tau}/m_0$ 的终值为 $Y{\bf1}_A/m_0$，故
$$
 Y>0\ \text{于 } A,\qquad E_{\mathbb P_x}[Y{\bf1}_{A^c}]=0 .
$$
由此定义条件路径律 $Q^*_{t,x}$。在该律下 $m_r$ 从不碰零，原路径满足
$$
 dX_r=[b(X_r)+F_r]dr+\sqrt{2D}\,d\widehat W_r,\qquad
 F_r=2D\,\partial^2 P_{t-r} f(X_r)v_r/m_r .                        \tag{4}
$$
切向仍按 $\dot v_r=J(X_r)v_r$，不能把 $F_r$ 对状态的导数加进去。控制只改变原噪声的抽样律。条件初值和时长已知，$F$ 对行进中的路径适应。

对任一有限熵路径律 $Q_x\ll\mathbb P_x$，由终端密度的条件期望鞅在原 Brownian 滤过中的表示，同样存在适应漂移 $F$，且
$$
 H(Q_x\mid\mathbb P_x)=\frac{V}4 E_{Q_x}\int_0^t\|F_r\|^2dr .         \tag{5}
$$
具体地，密度鞅 $Z$ 的随机对数系数为 $F/\sqrt{2D}$。在 $1/j<Z<j$ 且二次变差有界时用 Girsanov 及 $Z\log Z$ 的 Itô 公式，再由终端有限熵给出的条件 Jensen 一致可积性及单调收敛去停时。零密度事件在 $Q_x$ 下为零概率。(4) 对应的终端密度在固定 $t,x$ 时有上界。

## 3. 精确变分与两种约束

设 $\nu\ll\mu$ 是初态，$v_0(x)$ 为可测的 $M$ 单位向量。给定初态的路径律为 $Q_x$，记 $Q=\nu Q_x$，初态熵和条件路径的平均熵均有限。$c_t=\langle e,n_t\rangle$。取以下一类约束即可。

1. 对 $\nu$ 几乎每个 $x$，$m_0>0$ 且 $Q_x(\tau>t)=1$。
2. 选择可测事件 $A_x$，在其上 $Y>0$，要求 $Q_x(A_x)=1$ 且 $E_{\mathbb P_x}[Y{\bf1}_{A_x^c}]\ge0$。这一版只用原过程的有号终值，不需给出反向半群。

两版均有
$$
 \boxed{\displaystyle
 \tfrac12\log A_t=
 \sup_{\nu,v_0,Q_x}\left\{
 E_Q\!\left[\int_0^t(\lambda_r-\tfrac{V}4\|F_r\|^2)dr+\log c_t\right]
 -\tfrac12 H(\nu\mid\mu)\right\}.}                              \tag{6}
$$
若 $A_t=0$，空上确界记作负无穷。设 $A_t>0$。第一版是第二版的特例。第二版的条件熵不等式给
$$
 E_{Q_x}\log Y-H(Q_x\mid\mathbb P_x)
 \le\log E_{\mathbb P_x}(Y{\bf1}_{A_x})
 \le\log m_0\le\log\|\partial P_t f(x)\|_G .
$$
对初态再用一次熵不等式，注意系数 $1/2$，代入 (5) 和 $\log Y=\int_0^t\lambda_rdr+\log c_t$，即得上界。取
$$
 v_0(x)=G\partial P_t f(x)/\|\partial P_t f(x)\|_G,\qquad
 \frac{d\nu}{d\mu}=\|\partial P_t f\|_G^2/A_t,\quad Q_x=Q^*_{t,x}.     \tag{7}
$$
初态零权重点任取方向。于是两版均取等。初态密度有界，条件熵至多 $\beta t-\log m_0$，因 $m_0^2|\log m_0|$ 在有界区间有界，平均有限。负对数终值也可积，由 $Y|\log Y|$ 有界及同一初态权重得出。第一版更有精确余差，任一可行策略的目标距最优值等于初态相对最优初态的熵之半加上条件路径相对 $Q^*_{t,x}$ 的平均熵，这是直接代入两个密度所得。

若只要求 $c_t>0$ 就会把 $m_0$ 换成 $E_{\mathbb P_x}Y_+$，从而抹掉相反符号的贡献。若连 $\log c_t$ 都删去，得到的无约束控制问题也仅给上界。


## 4. 发散所必需的长时联合预算

若沿一族 $R\to\infty,\ \beta_R\in[0,.234]$ 有 $\chi_e\to\infty$，即使 $e=e_R$ 也可由 (2) 选子列和 $t_R\to\infty$ 使 $\tfrac12\log A_{t_R}\ge-o(t_R)$。事实上对任一正整数 $j$，若每个充分大盒在全部 $t\ge j$ 上有 $A_t\le e^{-t/j}$，配合短时 $A_t\le e^{2\beta t}$ 就会给 $\chi_e$ 统一上界。故可让 $j$ 沿子列发散。对 (7) 的实际控制律，
$$
 \boxed{\displaystyle
 \frac{E_Q\int_0^{t_R}\!\!\left[B_r+\tfrac{V}4\|F_r\|^2\right]dr
       +\tfrac12 H(\nu\mid\mu)+E_Q[-\log c_{t_R}]}{t_R}
 \ \le\ \beta_R+o(1).}                                             \tag{8}
$$
每项非负，$B_r$ 来自 (1)。因此途中路径熵加上初态熵的一半每单位时间合计至多 $.234+o(1)$，与模式个数无关。$F_r$ 的物理二范数均方时间平均至多 $(.936+o(1))/V$。任何替代轨迹若需要随体积增长的熵率，均不能用来实现 (8)。

这与先对整张 Jacobian 求算子范数不同。方向在看到噪声之前选定，末端投影保留符号，一切路径偏置都付出熵代价。若能证明所有可行控制下 (8) 的左边在充分长时间都至少为 $\beta_R+\delta$，其中 $\delta>0$ 与盒长无关，则由 (6)、(2) 得统一易感度上界。仅有 (8) 本身不能反推实际发散，还须对全部时间的 $A_t$ 积分判定。本文没有证明深质量的严格余量，也没有把易感度判据等同于任意定义的二阶矩长度判据。

