# 用原 M1 的受控动力学检验 KL 尾部

本节给出 tail.md 式 (2) 的另一种充要判据。无需直接估计无噪倒片小球。可以构造一条带额外漂移的辅助轨道，验证最坏 $h$ 概率质量上的轨道匹配和漂移能量。它是原动力学的变测度证明，不改变所测过程、初态、驱动、噪声或五帧。实际临界族上所需的控制尚未构造。

## 1　单一控制问题

沿用 tail.md 的 $X,\mu,\nu,J,H,I,M,T_h,b_h$。$h$ 是选定的概率，与帧距无关。记真实正驱动有限盒的隐藏路径律为 $P$，由真实初态 $\rho$ 和之后的独立 Brownian 增量生成。令 $X(\omega)$ 取五次原曝光的白化无噪读出。连续方程在真实实正交坐标中为

$$
 d\phi_t=\mathfrak b(\phi_t)dt+\sqrt 2\,dW_t,\qquad 0\le t\le .016.
$$

允许第二条路径的律为任意 $Q\sim P$，$D(Q\|P)<\infty$。用第二条路径自身的初态和自然滤过表示它，

$$
 d\phi'_t=[\mathfrak b(\phi'_t)+f_t]dt+\sqrt2\,dW_t^Q,\qquad
 r_0=\frac{dQ_0}{d\rho}(\phi'_0),\quad
 R_f=\frac14\int_0^{.016}|f_t|^2dt .
$$

再允许任意耦合 $\gamma$，第一边际为 $P$，第二边际为 $Q$。这一步无需双边适应，也不要求 $W^Q$ 在扩大后的双轨滤过中仍是 Brownian。仪器噪声独立于整个耦合。定义

$$
 d_*=X(\omega)-JX(\omega'),\qquad
 U=\tfrac12|d_*|^2+(\log r_0)_++R_f,\qquad
 \mathcal E_h=\inf_{Q,\gamma} T_h^\gamma(U).
$$

两项噪声各自决定系数。仪器白化以后距离系数是 $1/2$，真实场扩散为 $\sqrt2$，所以漂移费用为 $1/4$。初态改变单独付费。对于 $H>0$，

$$
 \begin{aligned}
 \sqrt I&\le\sqrt{\mathcal E_H}+\sqrt{H(2+\log(1/H))},\\
 \sqrt{\mathcal E_h}
 &\le\sqrt I+\sqrt{h(B_h+1/e)}+\sqrt{hG_h}
                 +(1+\sqrt3)\sqrt{h\log(2/h)} .                   \tag{C1}
 \end{aligned}
$$

其中 $B_h,G_h$ 见 tail.md 第 2 节。故 $|\sqrt I-\sqrt{\mathcal E_H}|\le C_d\sqrt{Hb_H}$。当 $M\le s^{O(1)}$、$s^{-O(1)}\le h\le1$，

$$
 \boxed{\ 
 I\le h s^{o(1)}
 \quad\Longleftrightarrow\quad
 H\le h s^{o(1)}
 \quad\text{且}\quad \mathcal E_h\le h s^{o(1)} .
 \ }                                                            \tag{C2}
$$

与小球版本的区别在于，右边的第二项可通过构造单条控制及耦合从上方证明。令 $Q=P$ 会给无控耦合的充分条件；强行限制初态、要求双向适应或固定同一驱动噪声，均只保留充分方向。对于 $H$ 已知上端的相机，若能令 $U$ 超过某个次幂阈值的积分损失不超过目标阶，就无需估计整片方向 KL 的罕见读数。

## 2　路径分解

以下对任意已选的 $Q$ 在其自身的历史上计算。写 $r=dQ/dP$，有

$$
 \log r=\log r_0+M_f+R_f,\qquad
 M_f=\frac1{\sqrt2}\int f_t\cdot dW_t^Q,\qquad
 E_Q e^{\lambda M_f-\lambda^2R_f}\le1\quad(\lambda\in\mathbb R).
                                                                    \tag{C3}
$$

为说明分解的适用范围，取初态与后续 Brownian 的乘积空间。固定盒真实过程强解且非退化加性噪声可由路径还原。正密度鞅 $r_t=E_P[r|\mathcal F_t]$ 由 Brownian 鞅表示写成 $dr_t=r_t v_t\cdot dW_t$。这是在含独立初态的滤过中使用表示，可先对初态的简单函数与 Brownian 柱函数作乘积，再由稠密性和局部化推广。Girsanov 变换给 $W^Q=W-\int v_tdt$，令 $f=\sqrt2\,v$。对 $\log r_t$ 应用 Itô 得 (C3)。严谨地，停在密度或其倒数、累计二次变差的有界层上，停时相对熵不超过 $D(Q\|P)$，故

$$
 E_Q\int_0^\tau |v_t|^2dt/2\le D(Q\|P)-D(Q_0\|\rho).
$$

去停时后能量可积，随机积分二范收敛。最后的不等式是正局部鞅的上界。不需要额外的跨盒指数矩。公式只用 $Q$ 边际，故在任意耦合下仍可取同样的无条件期望。

## 3　从一个耦合得到 KL 上界

加上独立标准仪器噪声 $N$，$Y=X+N$。如 tail.md 的高斯平移，此时还需乘上逆密度，得到

$$
 E_{\gamma,N}\left[
 r(\omega')^{-1} e^{-N\cdot d_*-|d_*|^2/2}\mid Y\right]=q(Y)/p(Y).
$$

条件 Jensen 后有 $L(Y)\le E[\log r+N\cdot d_*+|d_*|^2/2|Y]$。由 (C3) 和先积掉独立 $N$，

$$
 E_{\gamma,N}\exp\{\lambda(M_f+N\cdot d_*)-\lambda^2(R_f+|d_*|^2/2)\}\le1.
$$

按 $a=w^2$ 倾斜，$E a=H$，对数 Jensen 再优化 $\lambda>0$，得到

$$
 I-2H\le E_p[w^2L]\le T_H(U)+2\sqrt{H\log(1/H)T_H(U)}.
$$

取下确界得 (C1) 第一行。若 $T_H(U)$ 无穷则上界平凡。

## 4　反向构造及正确的适应性

令 $C(x)=-\log E_P\exp[-|x-JX(\omega')|^2/2]$。给定第一条路径，取第二条路径的条件律

$$
 \frac{dQ_x}{dP}(\omega')=\exp\{C(x)-|x-JX(\omega')|^2/2\},\qquad x=X(\omega).
$$

将该耦合的第二边际 $Q=\int Q_x\,d\mu(x)$ 代入第 2 节。它与 $P$ 等价，且 $D(Q\|P)\le E_\mu D(Q_x\|P)\le E_\mu C(X)<\infty$。最后一步用 Jensen 与 $M<\infty$。**额外漂移来自混合后边际 $Q$ 的密度鞅**。构造耦合时用到了第一条路径的完整电影，不能把相同的未来信息带入第二条路径自身的滤过。

设 $\Lambda=\log(r/(dQ_x/dP))$，则 $E_\gamma[e^\Lambda|X]=1$。逐路径有

$$
 U=C(X)+\Lambda-M_f+(\log r_0)_- .
$$

任意 $0\le a\le1,\ E_\gamma a=h$，设 $t=E_\gamma[aU]$。因 $E_Q e^{(\log r_0)_-}\le2$，对 $\Lambda$ 和初态负部使用倾斜 Jensen，对 $-M_f$ 使用 (C3) 后优化，

$$
 t\le T_h(C(X))+h\log(1/h)+h\log(2/h)+2\sqrt{h\log(1/h)t}.
$$

于是 $\sqrt{\mathcal E_h}\le\sqrt{T_h(C(X))}+(1+\sqrt3)\sqrt{h\log(2/h)}$。代入 tail.md 式 (3)–(4) 得 (C1) 第二行。(C2) 的充分方向还用到 $\mathcal E_H\le\max(1,H/h)\mathcal E_h$，其证明是在每个固定耦合上比较最高质量的平均再取下确界。$H=0$ 时 $I=0$，(C1) 第二行保持有效。

以上是有限盒数学证明。其反向构造用于说明控制问题没有引入更强的幂次要求，并未给出原临界轨道上能量足够小的显式漂移。
