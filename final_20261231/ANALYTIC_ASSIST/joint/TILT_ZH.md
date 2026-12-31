# 允许稀有状态主导的联合响应证书

固定原 M1、尖球、零外场及 $a=.18\sqrt3$，$D=1/V$，$\mu$ 为真实稳态。以下结果去掉[截断证明](TRUNCATED_ZH.md)对原响应梯度高于一阶矩的要求，也不必指定慢分区。所有重加权只在推导内使用，最终两项仍是**原分布的原有号响应**。

任取 $d_R\to\infty$，记 $v=\partial\psi/d_R,\ -L\psi=q-Eq$，$A=P|\nabla X|^2$。取正的状态权 $W$ 及数 $\delta>0$，可随盒长改变，满足
$$
 EW=1,\quad W\ge\epsilon>0,\qquad
 \log E W^2=O(V),\quad \delta\to0,\qquad
 \delta E[W\log W]\to0.                                      \tag{1}
$$
下界 $\epsilon$ 固定。定义
$$
 \rho=\delta\int_0^\infty e^{-\delta t}P_t W\,dt,\quad
 d\nu=\rho\,d\mu,\qquad \mathcal N=E\frac{\|v\|^2}{\rho}.
$$
这里只用真实正向半群。$\nu$ 一般不是不变律。若 $\mathcal N=O(1)$，则原响应有界且满足
$$
 \boxed{\quad
 \frac{R_a R_F}{d_R^2}\ \ge\
 c\frac{R_F^2}{d_R^2}-\omega\mathcal N-o(1),\qquad
 |R_F|/d_R\le\sqrt{\mathcal N}.\quad}                           \tag{2}
$$
$c=\omega B_*+.0105,\ \omega$ 为[两次平移证明](../joint_flow/CENTERED_ZH.md)同一行的原常数。特别地在 $\beta=.234,.15625$，若 $d_R=|R_F|\to\infty,\ R_a/R_F\to0$，**每一个**满足 (1) 的权都必须有 $\liminf\mathcal N\ge c/\omega>4.16,8.36$（分别）。若该下极限有限只须选取有界子列。常权恢复整体时钟检验。新检验允许 $E\|v\|^2$ 发散，代价只计入不能由未来的非负权预测解释的部分。

## 1. 重加权的精确能量式

以下先把 W 取为有界光滑权，允许上界和导数依赖盒长。$L\rho=\delta(\rho-W)\le\delta\rho$，$E\rho=1,\ \rho\ge\epsilon$。设 $M=I-K/4,\ S=\langle v,Mv\rangle,\ w=v/\rho$，定义
$$
 \mathcal Q(w)=D\|\partial w\|_{M,{\rm HS}}^2-
                  \langle Mw,(Db)^T w\rangle .
$$
对 $S/\rho$ 使用原 L，所有 $|\partial\rho|^2$ 项被商的导数平方恰好吸收。用 $(L+(Db)^T)v=-e_0/d_R$ 得
$$
 \tfrac12 L(S/\rho)=
 \rho\mathcal Q(w)-\frac{\int v}{d_R\rho}
                    -\frac{S L\rho}{2\rho^2}.
$$
故
$$
 E_\nu\mathcal Q(w)\le \frac{\sqrt{\mathcal N}}{d_R\sqrt\epsilon}
                      +\frac\delta2\mathcal N=o(1).
                                                               \tag{3}
$$
固定盒先用有限时间 Poisson 积分，其梯度有界。额外源项 $\partial P_Tq/d_R$ 在二范数衰减，$\rho$ 的倒数有界，场导数平方及加回 $\beta\|w\|_M^2$ 的漂移二次型非负，故用下半连续性足够。详细固定盒极限见[真实响应](../fixed_test/RESPONSE_WARD_ZH.md)。另一条源恒等式无需对新密度使用 L，
$$
 E_\nu\int (X^2/6-\beta)w=E\int (X^2/6-\beta)v=1/d_R .
$$
同理 $E_\nu\int w=R_F/d_R,\ E_\nu\langle A,w\rangle=R_a/d_R$，且 $E_\nu\|w\|^2=\mathcal N$。这就是保留条件电流符号的关键。

## 2. 权的熵预算与原方程的平衡

令 $\mathfrak e=E W\log W$。由 Jensen 有 $E\rho^2\le EW^2,\ {\rm Ent}(\rho)\le\mathfrak e$。直接用 $\log\rho$ 配对 $L\rho$，
$$
 D E_\nu\|\partial\log\rho\|^2=
 \delta E[(W-\rho)\log\rho]\le\delta\mathfrak e=o(1).           \tag{4}
$$
用到了 $E W\log\rho\le E W\log W$。由[四次势指数矩](../fixed_test/STEIN_CLOCK_ZH.md)式 (3)，$Q=\int X^4$ 满足 $E\exp(cV Q)\le e^{CV}$。因此 $W,\rho$ 以及 $P_t\rho$ 下的 Q 的任意固定阶矩均一致有界。具体地，Cauchy 给阈值 M 以上概率至多 $\exp(C'V-c VM/2)$。该估计也适用于固定时间段上 Q 的时间平均。

对 $B=q,\|X\|^2/2$，由稳态乘积公式
$$
 E_\nu L B=-\delta E[B(\rho-W)]-2D E[\partial\rho\cdot\partial B]=o(1).
$$
于是原零模和径向平衡在 $\nu$ 下同样成立至 $o(1)$。从 $\nu$ 出发的任意固定时长轨道平均也可换回 $\nu$，证明在下一节。故由任意初态[正偏置定理](../fixed_bias/BIAS_ZH.md)可取 $\liminf E_\nu q\ge .04$。


## 3. 固定末窗的布朗分部逐壳转移

固定长度 H，对原稳态路径测度分别乘 $\rho(X_H)$ 和 $(P_H\rho)(X_0)$，所得两律记为 $\mathbb P_1,\mathbb P_0$。后者是从该初态密度出发的原动力学。由指数平均的分割
$$
 \rho=e^{-\delta H}P_H\rho+(1-e^{-\delta H})W_H ,
$$
其中 $W_H$ 为前 H 段 $P_t W$ 的规范化加权平均。故
$$
 \|P_H\rho-\rho\|_1\le2(1-e^{-\delta H}),\quad
 {\rm KL}(\mathbb P_1\Vert\mathbb P_0)
 ={\rm Ent}(\rho)-{\rm Ent}(P_H\rho)
 \le(1-e^{-\delta H})\mathfrak e=o(1).
$$
所以两条路径律的全变差趋零。按相同分割，$\mathbb P_1$ 下在时刻 u 的相对密度为 $P_{H-u}\rho$，与 $\rho$ 一范数相差 $o(1)$。这也证明了上节所述从 $\nu$ 出发的有限时间平均等价性。对有界外的观测须另外验证一致可积，四次势情形已在上节处理。

取[单点证明](../fixed_bias/BIAS_ZH.md)第 2 节的真实末端平移向量 $Z_i$ 和任何一壳 I。在 $\mathbb P_1$ 下给定终态的路径律不变，故
$$
 E_{\mathbb P_1}[Z_i\mid X_H]=-\partial_i\log\mu(X_H).
$$
要把 $D^2\sum_{i\in I}Z_i^2$ 的期望从 $\mathbb P_1$ 换至 $\mathbb P_0$，需处理稀有大值。记原随机积分的向量为 $\mathcal M=(DZ_i)_{i\in I}$，总二次变差迹为 B。由末窗公式及基的平方和，
$$
 B\le C_H(1+H^{-1}\int_0^H Q(X_u)\,du).
$$
在 $B\le M$ 上使用在迹首次到 M 时停止的鞅。其终值平方有一致有界二矩，在 $\mathbb P_0$ 下由鞅四阶不等式直接得到。但 $\mathbb P_1$ 下终端选取可能放大稀有事件，故使用更强的指数形式。

具体地，对迹停止的向量鞅，存在绝对常数 a 使
$E_{\mathbb P_0}\exp(\|\mathcal M_{\rm stop}\|^2/(aM))\le2$。
直接令 $Z=\|\mathcal M\|^2$，迹增量为 $dB$，有 $d[Z]\le4 Z dB$。取 $\theta(b)=1/(4M+2b)$，则
$\exp(\theta(B)Z-\int_0^B\theta(b)\,db)$
为非负局部上鞅，因 $\theta'=-2\theta^2$。停止后 $\theta\ge1/(6M)$，即可取 $a=6$。于是对 $U=\|\mathcal M_{\rm stop}\|^2$，熵变分不等式给
$$
 E_{\mathbb P_1}[U1_{U>K}]
 \le 12M\left({\rm KL}(\mathbb P_1\Vert\mathbb P_0)
       +\log E_{\mathbb P_0}e^{U1_{U>K}/(12M)}\right) .
$$
右侧先取大盒再令 K 趋无穷为零。这个变分不等式只需对指数倾斜密度用 KL 非负性。至于 $B>M$ 的原鞅和停止鞅，对足够大固定 M，该事件在原路径下概率至多 $e^{-c_H M V+C_H' V}$。原路径下鞅任意固定阶矩一致有界，由迹矩与鞅矩不等式得到。用 Hölder 的 $2,4,4$ 三个指数分别作用于路径密度、鞅平方、指示函数，由 (1) 可取 M 使尾贡献在两条路径下都趋零。故原壳平方期望可交换，误差 $o(1)$。

在 $\mathbb P_0$ 下直接用真实 Itô 等距，用前述各时刻的四次势矩转移。先大盒，后 $H\to\infty$，得到原先所有壳的相同上界，其中 $m,z,Q,G$ 换成 $\nu$ 的矩。最后，若 $p$ 为 $\nu$ 的密度，则
$$
 D\|\partial\log p-\partial\log\mu\|_{L^2(\nu)}
 \le \sqrt{D\delta\mathfrak e}=o(1)
$$
由 (4) 成立。故以 $\partial\log p$ 本身作真正的末端得分分部，壳上界保持。该证明只需要有限个固定壳，不要求按单坐标控制舍入误差。

## 4. Fisher 迹与最终配方

$\nu$ 的状态密度严格满足
$$
 L^*p-2D\,{\rm div}(p\,\partial\log\rho)=-\mu L\rho .
$$
这里 $L^*$ 为相对于 Lebesgue 测度的前向算子。记 $S_p=\partial\log p$，对 $\log p$ 积分得
$$
 D^2 E_\nu\|S_p\|^2=-D E_\nu{\rm div}\, b+
 2D^2 E_\nu[\partial\log\rho\cdot S_p]+D\delta E[(\rho-W)\log p] .
$$
第二项由 (4) 与壳总和为 $o(1)$。末项只需上包。按[截断证明](TRUNCATED_ZH.md)第 2 节的高斯熵界，$E_\nu\log p+(N/2)\log(2\pi D)\le C V$。另一方面
$$
 E[W\log p]\ge -(N/2)\log(2\pi D)-E[W\|X\|^2]/(2D)
                          -\mathfrak e+\log\epsilon ,
$$
由 $\mu W$ 相对于协方差 D 高斯的 KL 非负及 $E W\log(W/\rho)\le\mathfrak e-\log\epsilon$。末项因此上界为 $o(1)$。固定盒的熵积分可先用相对高斯的截断对数再取极限，同[截断证明](TRUNCATED_ZH.md)。有界正权、原场矩、有限 Fisher 及上面两条熵界保证可积。

故[两次平移证明](../joint_flow/CENTERED_ZH.md)式 (6) 中的总迹扣减仍成立至 $o(1)$，该扣减只用到正系数乘总迹的上界。将该文的代数应用于 $\nu,w$，所有静态量都在同一 $\nu$ 下，两个源项由 (3) 及零模恒等式支付，得 (2)。实际响应有界来自 $\mathcal N$ 及 $E_\nu\|A\|^2\le C E_\nu Q$。对一般 W，可逐盒选有界光滑正权在二范数逼近，规范化后保持下界 $\epsilon/2$ 及 (1)。半群二范数收缩给 $\rho$ 同样逼近，取逐点子列，再以 $2\|v\|^2/\epsilon$ 支配得到各固定盒 $\mathcal N$ 收敛。逐盒误差可任意小，不涉及一致逼近速度。

这项定理给出了可优化的真实有号检验，尚未证明原深负质量下某个 W 一定通过。没有增加物理积分、读取确认集或改动冻结参数。

