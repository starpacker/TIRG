# 原 A 五帧的六窗口增量测试与正核三阶余项

**结论。** 在原 $R=3$ 连续稳态、原物理驱动方向上，有一条只用原五帧的反序奇四腿测试 $\mathcal D_h$ 满足
$$
 [g^2]E_g\mathcal D_h=G(0,0,0)+h^3\mathcal E_h,\qquad
 G(0,0,0)<-286.7 .
$$
$\mathcal E_h$ 由三个相邻时间差的三阶偏导作非负加权，总质量恰为 $13/10$。不需要为 $h,h^2$ 项付费。只要下述 $G$ 的三阶混合偏导在原时距范围内都不超过 $3.44\times10^9$（单侧），就能排除五帧全消。**尚未证明实际三阶偏导满足这个门槛。** 以下 $G$ 有自己的归一化，不能套用旧四腿单臂的数值。

## 1. 原测试及有序表示

令 $a=(1,0,0), b=(-1,-1,0), c=(1,2,0), e=(0,1,0), z=-2b$，本页 $b$ 已含负号。$\Delta_{pq}X=X(qh)-X(ph)$，$h=1/250$。取
$$
 D=\frac1{432h^4}\Re\left[(\Delta_{01}X_c)
 \sum_{p<q} m_{pq}(\Delta_{pq}X_a)(\Delta_{pq}X_b)^2\right],
 \qquad\mathcal D_h=D-D\circ{\rm rev}.
$$
$m_{12},m_{13},m_{14},m_{23},m_{24},m_{34}$ 依次为 $1872,-189,16,-720,27,144$。将各腿换成去掉已知增益的相机读数不改变均值。重复的是同向非共轭复噪声，没有任何相反动量配对。

设 $M_i$ 为乘 $X_i$，$d_i=\partial_{X_{-i}}$，$C_i=[L_g,M_i]=b_{g,i}+2d_i$，$b_{g,i}=L_gX_i$。对四标签词 $w$ 定义
$$
 U_w(r_1,r_2,r_3)=\Re\mu_g\left(C_{w_0}P_{r_1}^g C_{w_1}P_{r_2}^g C_{w_2}P_{r_3}^g C_{w_3}1\right).
$$
把 $(a,b,b)$ 的六个带标签置换记为 $\pi$，$w=(c,\pi)$。置
$$
 G(r)=[g^2]\frac16\sum_\pi \big(U_w(r)-U_{w^{\rm rev}}(r^{\rm rev})\big).
$$
原核微分每个曝光时刻一次得到 $C_i$。跨越相等时刻时不会产生接触原子，因为 $[M_i,M_j]=[C_i,M_j]=0$，包括重复 $b$。严格地可逐一积分其余时间点固定时的分段一阶导数，先前插入的 $C_i$ 均与本次 $M_j$ 对易。反序有四个负号。到达扇区边界时保留该排序的单侧值。固定盒多项式矩、流变分及弱系数换序沿用邻包 TIRG_Phase03_Agent3_FixedGap/gap/curvature.md。

令 $t$ 均匀于 $[0,1]$，另取三个独立均匀数排序为 $u_1<u_2<u_3$，与 $t$ 独立。定义 $\xi=(1,0,0),\ \eta=(u_1,u_2-u_1,u_3-u_2)$。记 $y=p-1,\ d=q-p,\ A_{yd}=m_{pq} d^3/432$，则
$$
 [g^2]E_g\mathcal D_h=\sum A_{yd}E_{t,\eta}\,G(h[(t+y)\xi+d\eta]).
 \tag{1}
$$
这里 $t$ 是首个增量采样点到第一间隙右端的归一化距离。后三个均匀点来自同一三腿窗口，排序恰对应上面的六置换平均。

## 2. 五帧允许的精确消元

固定 $\eta$，记 $F(x,d)=G(h[x\xi+d\eta])$。用 $\Delta_x,\Delta_d$ 表示参数的单位前差。直接合并式 (1) 的六项，得到
$$
\begin{aligned}
 &\int_0^1\left(F(t,0)-\tfrac12\Delta_x F(t,0)+\tfrac13\Delta_x^2 F(t,0)\right)dt\\
 &+\int_0^1\left(\Delta_d^3+\tfrac12\Delta_x\Delta_d^2+
                   \tfrac13\Delta_x^2\Delta_d\right)F(t,0)dt .
\end{aligned}
$$
第一行减 $F(0,0)$ 等于 $\int_0^3 K(v)\partial_x^3F(v,0)\,dv$。将三个区间的积分权 $11/6,-7/6,1/3$ 代入 Taylor 积分式，依次得到
$$
 K(v)=\begin{cases}
 v^2/2-11v^3/36,&0\le v\le1,\\
 (3-v)^3/18-(2-v)^3/4,&1\le v\le2,\\
 (3-v)^3/18,&2\le v\le3.
 \end{cases}
$$
每段非负，质量 $1/4$。第二行每个三次前差都等于正单位立方上对应三阶导数的积分。所有到达点均在 $r_j\ge0,\sum r_j\le4h$。将 $h^3$ 提出，$\eta$ 各分量非负且 $\sum\eta_j=u_3$，$Eu_3^m=3/(3+m)$。所以三阶导数费用之和为
$$
 1/4+Eu_3^3+\tfrac12 Eu_3^2+\tfrac13 Eu_3=13/10 .
$$
这个常数对统一三阶上界锐利，取 $G=(\sum r_i)^3/6$ 达到。还可对不同偏导分别定价。对 $\partial_1^i\partial_2^j\partial_3^k G$，$i+j+k=3$，费用仅依赖 $i$，依次是 $1/20,1/10,11/60,13/30$。stencil.py 对全部混合矩独立复算。直接对原六项取绝对值会把总费用放宽到 $1367/72$。

## 3. 真静态锚点

采用前包 TIRG_Phase03_Agent3_Propagation 的零模平移、稳态分数 $s$ 和试探 $p$。平移后的一阶漂移为 $V$。由于 $[C_i,C_j]=4g(K_i-K_j)X_{i+j}$，且该乘法与剩余两腿的 $C$ 都对易，零间隙表达式是 $C_c$ 与后三腿对称积的交换子。令 $b_i=b_{0,i}$ 为被动漂移，取以下两个三元组 $(i,k,w)$：
$$
 (a,e,54),\qquad (b,z,36).
$$
$54=2(K_c-K_b),36=K_c-K_a$。记 $A_{ib}=\{C_i,C_b\}/2$。整理得到
$$
 G(0)/4=\sum w [g]\Re\mu_g(X_k A_{ib}1).
$$
$A_{ib}1=b_{g,i}b_{g,b}+d_i b_{g,b}+d_b b_{g,i}$。对漂移显式求导后，$V_i b_b+d_b V_i$ 和另一对在乘 $X_k$ 后各自的被动均值为零，因 $d_b X_k=d_i X_k=0$ 以及被动 Gibbs 分部积分。故只剩真实 $s$ 的配对。再用 $d_i b_b=d_b b_i=-(\phi^2)_{-k}/2$，得
$$
 G(0)/4=\Re\sum w\,\mu(X_k d_i d_b s)-\frac12\Re\mu(sH),\quad
 H=54 X_e(\phi^2)_{-e}+36 X_z(\phi^2)_{-z}.
 \tag{2}
$$
这里可将二阶微分按弱形式理解为 $\mu X_k d_i d_b s=-\mu X_k b_i d_b s$，无需单独的二阶可积性。

**静态三次项。** static.cpp 沿用前包 gap/static_e.cpp 的双 Poisson 试探及向外区间算法，把源改成 $H$ 的立方平均，含每个 $X_k(\phi^2)_{-k}$ 的 $2X_0/q_k$ Wick 收缩。$q_k=K_k+5/2$。首次试探保留 120 个修正并迭代一次，第二试探取 60 个并迭代一次。用同一密度与分数费用 $\sqrt{.09441}$、$42.3$ 乘全部生成残差的高斯标准差，得
$$
 -15.594<\Re\mu(sH)<-1.339 .
$$

**已知分数。** 对每个三元组，
$$
 d_i d_b p=\left[\frac{\sum_{v\in(i,b,k)}q_v(K_i+K_b+K_k-2K_v)}
 {q_i+q_b+q_k}-42\right]X_{-k}.
$$
由前包 path/second.md 的实多项式直接微分（重复腿按标签），系数为 $-942/29,-3054/77$。写 $A_j^0=K_j+1$。用 TIRG_Phase03_Agent3_FixedGap/gap/curvature.md 第 2 节的 $P_k=\mu|X_k|^2\ge1/(A_k^0+3.396/2)$，两项总和小于 $-169.0609$。

**未知分数。** 写 $\epsilon=s-p$，$E$ 为前包 path/second.md 的平移真实向量残差，$\|D\epsilon\|_2\le\|E\|_2$。由其 ledger.json 与 second.py 的有理上界，$\gamma |E|^2$ 小于 $5.5967-.24836$ 加上平移后零阶项的平方，$\||E|\|_{4,\gamma}<10.35$。用 $\chi^2<.09441$，
$$
 \|D\epsilon\|_2\le\sqrt{\gamma |E|^2+\sqrt{.09441}\,10.35^2}<6.187.
$$
对第一三元组把两种分部积分顺序平均，第二组两腿相同。把所得 $(i,l,k)$（$l$ 是留给 $d_l\epsilon$ 的腿）按 48 个有符号置换作平均，相同指标合并，记系数 $t_{ilk}$。费用为上式乘
$$
 \left(\sum_l\mu|\sum_{i,k} t_{ilk} X_k b_i|^2\right)^{1/2}.
$$
真正的平方费用可用下列三项之和上包：
$$
 \sum_{ilk}t_{ilk}^2 A_i^0/A_k^0+
 \sum_{ilk}t_{ilk} t_{kli}
 +\frac{C_Z}{2}\sum_l\left(\sum_{ik}|t_{ilk}|/\sqrt{A_k^0}\right)^2,\quad
 C_Z=3.396+\sqrt{2\sum_j (A_j^0)^{-2}} .
$$
确实两次 Gibbs 分部积分使 $\mu(X_k b_i\overline{X_m b_j})$ 变为势 Hessian 的 $(i,j)$ 项乘 $X_k\bar X_m$ 的期望，再加 $\delta_{im}\delta_{jk}$。裸 Hessian 给第一项，额外收缩给第二项。四次势 Hessian 的单个元绝对值至多 $Z/2$，$Z=\sum|X_j|^2$。对偶函数白化谱隙 2 给 $\operatorname{Var} Z\le2\sum_j P_j/A_j^0$ 和 $\operatorname{Var}|X_k|^2\le P_k/A_k^0$（后三元组的 $k$ 均非零）。由 $\mu Z\le3.396$ 及 $P_k\le1/A_k^0$ 得 $\mu Z|X_k|^2\le C_Z/A_k^0$，用 Cauchy 即得第三项。

anchor.py 复算三项上端 $116.198,30.375,62.990$。保留内部未截有理值，未知分数费用小于 $89.564$，由 (2) 得 $G(0)<-286.7$。原 $h=.004$ 乘 $13/10$ 和 $3.44\times10^9$ 的三阶费用小于 $286.21$。若实际偏导门槛成立，就有严格负裕量 $.49$。本页没有把静态符号或矩消元当作完整有限时符号。

## 4. 本地复算

~~~sh
g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math static.cpp -o /tmp/fourth_alt
/tmp/fourth_alt
python3 -B anchor.py
python3 -B stencil.py
~~~


## 5. 三个谱参数的非负亏损公式

对后续被动谱或有限 Ritz 矩阵计算，可以直接避开三阶导数的高频增长。把式 (1) 的输入取为 $\exp(-\lambda\cdot r)$，各 $\lambda_j\ge0$。固定 $\eta$，先平均 $t$。记
$$
 \alpha=h\lambda_1,\quad \beta=h\,\lambda\cdot\eta,\qquad
 u=1-e^{-\alpha},\qquad v=1-e^{-\beta}.
$$
则窗口乘子恰为
$$
 M_\eta(\lambda)=\frac{u}{\alpha}
 \left[(1-v^3)+(1-v^2)u/2+(1-v)u^2/3\right].
$$
代入 $A_{yd}$ 即得。用 $-\log(1-u)=\alpha$，有
$$
 1-M_\eta=\frac{u}{\alpha}
 \left[v^3+\frac{v^2u}2+\frac{vu^2}3+\sum_{m\ge3}\frac{u^m}{m+1}\right]\ge0 .
$$
$\alpha=0$ 取连续值。故所有三谱元的滤波都在 $[0,1]$，且对每个速率单调不增。对 $v$ 显然。对 $u$，分子分母按幂展开，系数比依次为 $1-v^3,1-v^2,1-v,0,\ldots$，非增。对比值求导并合并每对幂次即可。由上一节的正核界再得到
$$
 0\le 1-E_\eta M_\eta\le\min\left(1,h^3\sum_{i+j+k=3}c_i
 \lambda_1^i\lambda_2^j\lambda_3^k\right),
 \qquad (c_0,c_1,c_2,c_3)=(1/20,1/10,11/60,13/30).
$$
即使只保留到高阶，$v,u$ 也可直接作有界的被动半群差。此结论是谱元乘数的界。真正的 $[g^2]$ 还含插入对应的除法差、有号谱系数与静态密度项，不能将逐元非负解释为整个真实有号和同号。

后续 radii.md 直接估计六窗口的累计七阶积分余项，另对四个时距的联合零点给出不同平移率下的严格区间和原时距比较原理。
