# 联合有号界只需常见响应的二阶矩

固定原 M1、物理尖球、零外场和 $a=.18\sqrt3$。沿大盒子列，取任意正标度 $d_R\to\infty$，例如 $\chi=V{\rm Var}(q)$ 或 $|R_F|$（在发散时）。置
$$
 v=\partial(-L)^{-1}(q-Eq)/d_R,\quad
 A=P|\nabla X|^2,\quad F(v)=\int v,\qquad M=I-K/4.
$$
符号、有限盒正则性和场矩沿用[混合梯度证明](../joint_flow/MIXED_ZH.md)、[固定盒逼近](../fixed_test/RESPONSE_WARD_ZH.md)及[慢格](../fixed_bias/SLOW_SLICE_ZH.md)。全篇使用原生成元。

**结论。** 设 $\|v\|$ 有一致的某阶 $1+\delta>1$ 矩。取任意一格 B，允许随盒变动，$\liminf\mu(B)>0$，并对每个固定时间 $t>0$ 有
$$
 \Pr_\mu(1_B(X_t)\ne1_B(X_0))\to0 .
$$
整空间总可以作一格。记 $E_B$ 为稳态按 B 条件化。沿子列使以下极限存在
$$
 r=\lim E_B F(v),\qquad t_a=\lim E_B\langle A,v\rangle,\qquad
 n=\lim_{J\to\infty}\lim_R E_B\min(\|v\|^2,J).
$$
由紧性可先取 $\|v\|$ 条件分布的弱极限，再计算 n。允许 $E_B\|v\|^2\to\infty$ 而 $n<\infty$。则
$$
 \boxed{\qquad t_a r\ \ge\ c r^2-\omega n .\qquad}             \tag{1}
$$
这里取[两次平移证明](../joint_flow/CENTERED_ZH.md)全窗各行的 $\omega$ 和 $c=\omega B_*+.0105$。例如

| 固定 $\beta=-\tau$ | $B_*$ | $\omega$ 小于 | $c/\omega$ 大于 |
|---|---:|---:|---:|
| .234 | 4 | .062319 | 4.16 |
| .15625 | 8 | .029030 | 8.36 |

特别地，若 $|R_F|\to\infty$，取整空间及 $d_R=|R_F|$，则 $R_a/R_F\to0$ 要求常见响应的 n 至少达到相应比值。仅靠概率趋零事件上的平方能量，即使足以使 $\chi T_q/R_F^2$ 发散，也无法在上述一阶可积条件下支付抵消。本结论未断言原模型一定满足这些矩条件。

## 1. 截断原向量，保留完整导数代价

设 $S=\langle v,Mv\rangle$，$B'=Db$ 为漂移的 Jacobian，$\partial$ 为场坐标导数。写
$$
 \mathcal E(v)=\beta S-\langle Mv,(B')^T v\rangle\ge0,\quad
 \mathcal Q(w)=D\|\partial w\|_{M,{\rm HS}}^2+\mathcal E(w)-\beta\|w\|_M^2 .
$$
非负性逐状态来自混合证明式 (2) 之前的配方，空间梯度系数此处去掉 $s\beta$，两个端点仍严格为正。固定截断半径 $H>0$，置
$$
 g=(1+S/H^2)^{-1/2},\quad
 \Phi(S)=2H(\sqrt{H^2+S}-H),\quad w=g^{3/2}v .
$$
由 $(L+(B')^T)v=-e_0/d_R$ 及 $g+2Sg'=g^3$，
$$
 \tfrac12 L\Phi(S)\ \ge\
 D g^3\|\partial v\|_{M,{\rm HS}}^2+g\mathcal E(v)-\beta g S-gF(v)/d_R.
$$
在 M 球坐标中，从 v 到 w 的切向微分为 $g^{3/2}$，径向为 $g^{3/2}[1-3S/(2(H^2+S))]$，故导数算子范数至多 $g^{3/2}$。配合 $\mathcal E(w)=g^3\mathcal E(v)$ 给出
$$
 \mathcal Q(w)\le \tfrac12 L\Phi(S)+\beta(g-g^3)S+g F(v)/d_R. \tag{2}
$$
这样截断后仍可以用没有折扣的 w 导数做末端分部。w 不要求本身是梯度，混合证明的分部和配方均对任意向量成立。


## 2. 条件轨道的 Fisher 迹

从 $\mu(\cdot\mid B)$ 出发，用原动力学演化，记 $p_t$ 为全场密度，尖括号表示从时刻 1 到 T 的状态和时间平均。$\mu$ 不变给 $p_t\le\mu/\mu(B)$，这里右侧用密度表示。因此一切全局固定阶多项式矩都可照常控制。凡是一致有 $1+\epsilon$ 阶矩的观测，在固定 T 先让盒长趋无穷时，其时间平均与 $E_B$ 相差 $o(1)$，见[慢格证明](../fixed_bias/SLOW_SLICE_ZH.md)。后面再送 $T\to\infty$。不要对切片指示函数分部。

采用每个时刻自己的 $S_{t,i}=\partial_i\log p_t$。如[终端平移](../fixed_bias/BIAS_ZH.md)式 (2)–(4)，从混合初态做末端布朗分部，投影到当前状态即得 $-S_{t,i}$。因此对每个时刻可作真正的场坐标分部，时间平均后不多付任何费用。壳上界在双极限照常成立，先固定末窗长再送走 T，最后增长末窗。壳和时空单点矩只用空间平均，不要求初态分布空间平移不变。特别地，用长为 1 的线性末窗平移每个坐标得
$$
 \sup_{t\ge1}D^2 I_t=O(1),\quad I_t=E_{p_t}\|\partial\log p_t\|^2 ,
$$
因为 $D\sum_i E_{p_s}\|(Db)e_i\|^2\le C E_{p_s}(1+\int X^4)$，由 Fourier 基平方和与投影收缩直接得到。

还需证明[两次平移证明](../joint_flow/CENTERED_ZH.md)第 4 节扣减的整条 Fisher 迹在时间平均下依旧成立。令 $\gamma_D$ 为协方差 $D I$ 的中心高斯，$H_t=\int p_t\log p_t$。高斯对数 Sobolev 或直接对高斯热流积分，给
$$
 0\le {\rm KL}(p_t\mid\gamma_D)
 \le \tfrac D2 E_{p_t}\|\partial\log p_t+X/D\|^2=O(V).
$$
故 $H_t+(N/2)\log(2\pi D)=O(V)$，N 为实模数。也可直接证明所用的高斯界，沿保持 $\gamma_D$ 的 OU 半群 $\partial_s=D\Delta-X\cdot\partial$ 演化相对密度，熵的负导数为 D 倍相对 Fisher，梯度交换和 Cauchy 使该 Fisher 至多为初值乘 $e^{-2s}$。先对有界正光滑密度积分到无穷，再对平方根作截断光滑逼近及熵下半连续即可。
由原 Fokker–Planck 方程
$$
 \frac{dH_t}{dt}=-E_{p_t}{\rm div}\,b-D I_t,\qquad
 D^2\langle\|S_t\|^2\rangle
 =D\sum_i(9k_i-\beta+\langle\|X\|^2\rangle/6)+O((T-1)^{-1}).
                                                               \tag{3}
$$
固定盒可先用相对于 $\gamma_D$ 的密度 h 作熵计算，取二阶导数为 $1/h$ 在 $[1/j,j]$ 内、外面为零的凸截断，先去空间截断，再由单调收敛及 Cauchy 去 j 截断。相对流的漂移是 $b+X$，与相对得分都在时间状态二范数内，足以控制混合项。减去高斯的二次项后得第一式。第二式用 $D V=1$ 与状态散度的精确迹。式 (3) 给出了在非平稳初态上保留全窗系数的理由。


## 3. 取极限的顺序

将 (2) 沿上述时间段积分。$\Phi\le 2H\sqrt S$，端点贡献为 $O(H/(T-1))$。固定盒可先用有限时间 Poisson 近似取代 v，生成元多一个 $\partial P_u q/d_R$。它在该盒趋于零，所乘截断斜率向量有界，能量项用下半连续性，场坐标分部用固定盒 $H^1$ 收敛。因此
$$
 \langle\mathcal Q(w)\rangle
 \le O(H/(T-1))+\beta\langle(g-g^3)S\rangle+O(H/d_R).
$$
同法积分 $L F(v)=-1/d_R+\int (X^2/6-\beta)v$，给
$$
 \left|\langle \int (X^2/6-\beta)v\rangle\right|\le O(1/(T-1))+1/d_R .
$$
其中 $\|PX^2\|,\|A\|$ 的任何固定阶状态矩一致有界，由全局四次势与带宽内的光滑乘子界得到。故线性配对用 w 换 v 后误差随 $H\to\infty$ 一致消失，依次对 $\|v\|$ 有界和大于任意阈值两部分应用一致收敛与 Hölder。

取子列使 $(\|v\|^2,S)$ 在 B 下有联合弱极限。先 $R\to\infty$，再 $T\to\infty$，最后 $H\to\infty$。固定 H 时 $g S\le H\sqrt S$，$g^3\|v\|^2$ 有界，所以二者的条件轨道平均均能传到该弱极限。只需考虑 $n<\infty$。在极限律下再用 $S\le\|v\|^2$ 支配收敛，得到
$$
 \limsup\langle\mathcal Q(w)\rangle\le0,\quad
 \langle\|w\|^2\rangle\to n,\quad
 \langle F(w)\rangle\to r,\quad
 \langle\int(X^2/6-\beta)w\rangle\to0,\quad
 \langle\langle A,w\rangle\rangle\to t_a.                       \tag{4}
$$
特别要避免在原盒序列上直接令 H 增长。那样可能把已逃走的平方能量重新计入。

最后，把[两次平移证明](../joint_flow/CENTERED_ZH.md)的场代数用于 w 和时间状态平均。归一化取 $\langle F(w)\rangle$。若 $r=0$ 则 (1) 自动成立。否则该代数中的源项为
$$
 (h+\ell/2)\langle F(w)\rangle\langle\int(X^2/6-\beta)w\rangle
 -(\ell/2)\langle\mathcal Q(w)\rangle .
$$
这可从该文第 6 节的两条输入恒等式逐项读取，亦见[源项分解](../joint_ward/FORECAST_ZH.md)式 (1)。这里无需 w 真的解某个新方程。第一项趋零，第二项下极限非负。原场均值正性、径向平衡和两条壳上界均直接由任意初态的时间平均证明得到。扣减 Fisher 迹时用 (3)。全部系数按同一组极限静态矩消元即得 (1)。

上述证明还能去掉慢格假设，只须把 r、$t_a$ 与 n 的定义全换成相同的条件起点、实际轨道时间平均，按先大盒再长时间再去截断的顺序取收敛子列。此时没有从条件初态的长期平均回到初态本身。

## 4. 与真实条件电流的关系

取 $d_R=\chi\to\infty$，令 B 是标准化零模的慢区间。[真实通量恒等式](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md)给出
$$
 r=\lim E_B[(k-J_\psi)/{\rm Var}(q)] .
$$
式 (1) 控制的 $t_a$ 则保留了 $A$ 的所有非零模。有限慢分区各格若均有 $r_B>0$，则
$$
 \lim R_a/\chi\ge \sum_B \lim\mu(B)
       \left(c r_B-\omega n_B/r_B\right) .
$$
这里沿各量收敛的子列，允许忽略总概率趋零的格。无需先把 $J_\psi$ 当成小量，也不把各格的正响应从正均值推断出来。若出现 $r_B\le0$，必须保留原始乘积式。此处没有证明所有慢格都达到排除抵消所需的比率。

