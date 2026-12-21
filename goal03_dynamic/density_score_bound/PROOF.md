# 原三维稳态的全场力和相对得分

原三维连续稳态中，真实得分相对比较高斯的平方偏差不超过 **11.264171**。它控制一阶密度权重下的平均势，仍不能直接控制平方密度权重下的梯度能量。

沿用 [density_form 第 1 节](../density_form/PROOF.md)，在原 123 维实场记
$$
 Q_i=q_i=2.974+K_i,\qquad K_i=9|i|^2,\qquad Y=X-.824e_0,\qquad
 D=B+QY,\qquad V=\delta_\gamma D/2,\qquad r_\mu=d\mu/d\gamma .
$$
$\delta_\gamma$ 是高斯负散度，$v=B-\nabla\log\mu$ 为物理概率流速度。本页 V 与上游部分回执中的速度二矩同名，本文将后者一律显式写成 $\mu|v|^2$。最终有
$$
 \mu|D|^2\le12.258741609311,\qquad
 2\mu V=\mu|\nabla\log r_\mu|^2
       =\mu|D|^2-\mu|v|^2\le11.264170898778,\qquad
 \mu V\le5.632085449389 .                                            \tag{1}
$$
其中速度下端取 [feedback 的 V 第一端点](../feedback/budget.json)，与 [channel 的 full.lower](../channel/rescale.json) 相同。为证恒等式，$D=v+\nabla\log r_\mu$。速度二范有限，D 为多项式，故 $\nabla\log r_\mu\in L^2(\mu)$。把 $\log r_\mu$ 先作有界函数值截断，再乘大球截断，按 $\operatorname{div}(\mu v)=0$ 分部。固定函数值上界时去掉空间截断的误差由速度可积性趋零，再令函数值上界趋于无穷，得 $\mu v\cdot\nabla\log r_\mu=0$。高斯分部另给 $2\mu V=\gamma r_\mu\delta_\gamma D=\mu D\cdot\nabla\log r_\mu$。这些分部可用上游尾界，且正密度由椭圆稳态方程的正性保证。

## 1　同一稳态耦合与完整有序核

用 [burn_stein](../burn_stein/PROOF.md) 和 [free_mean](../free_mean/REPORT.md) 的同一弱联合律，$X=Z+W,\ Z=.824e_0+G$，$\gamma$ 是 Z 的边缘。置 $s=\|W\|,\ T=\langle W,KW\rangle$。下文所有混合估计都不假设 W 与 G 独立。定义
$$
 P_p(t)=E[s^p+t s^{p-2}T].
$$
二阶取 [transfer](../burn_stein/transfer.json) 和 [支持线](../strong_angular/supports.json)，四、六阶取 [mixed](../free_mean/mixed.json) 与 [checked](../free_mean/checked.json)。记 $S=Es^p,\ J=Es^{p-2}T$ 。已给的 $S\le a,\ J\le d,\ S/x+J/y\le1$ 下，$S+tJ$ 可由
$$
 \max_{0\le u\le \min(a,x)}\{u+t\min(d,y(1-u/x))\}
$$
控制。只需右端点及截到区间内的折点 $x(1-d/y)$，对可用支持线取小。$p=24/5$ 时，由 $P_p=E[s^{p-2}(s^2+tT)]$ 对 p 的对数凸性，取 $P_4^{3/5}P_6^{2/5}$。

每个三维整数动量均满足 $|i|\le3$，场与相机均未改动。令 $\xi_i=\sqrt{q_i}\,G_i$，复表示中 $\xi_{-i}=\bar\xi_i$。对 G 作完整 Wick 排序，[漂移的原核](../static_bridge/gaussian.py) 为
$$
 b_0=-\beta-\beta^3/6+\sum_i(K_i/50-\beta/2)/q_i,\qquad
 b_1=1.974-\beta^2/2-\sum_i1/(2q_i),\quad \beta=.824,
$$
$$
 b_2(i,j)=\frac{K_i+K_j-K_{i+j}}{100}-\frac{\beta}{2},\qquad
 b_3=-\tfrac16 .
$$
位移的 Taylor 展开是逐场恒等式
$$
 D(X)=D(Z)+R_1+R_2+R_3,\qquad
 (R_j)_k=\sum_{m=0}^{3-j}\sum_{I,J:\ \sum I+\sum J=k}
 \binom{m+j}j b_{m+j}(I,J)
 \frac{W_I:\xi_J:}{\sqrt{\prod_{i\in J}q_i}} .                        \tag{2}
$$
I、J 为有序槽组，长度为 j、m，$W_I$ 表示分量乘积。j 为 0 时记 $R_0=D(Z)$。Wick 正交给出按 $m=0,1,2,3$ 的 $\gamma|D|^2$ 贡献约为 $.000002014,\ .0000000113,\ 2.339888,\ 2.986525$。零模和所有壳都参与计算。

## 2　位移一二阶及高斯交叉项

给 $j=1,2$ 取 $w_I=(1+t\sum_{i\in I}K_i/j)^\alpha$。令 $M_j$ 为 (2) 中把 $W_I$ 换成 $1/\sqrt{w_I}$ 后以 k、I 为行列的高斯多项式矩阵。于是 $R_j=M_j u_j$，$u_j(I)=\sqrt{w_I}W_I$。按权 $|W_I|^2/s^{2j}$ 用凹性得
$$
 \|u_j\|^2\le s^{2j}(1+tT/s^2)^\alpha,\qquad
 E\|u_j\|^{2/\alpha}\le P_{2j/\alpha}(t) .
$$
$s=0$ 取连续值。取偶数 $r\ge2,\ \alpha=1-1/r$，有
$$
 E\|R_j\|^2\le(\gamma\|M_j\|_{\rm op}^{2r})^{1/r}P_{2j/\alpha}(t)^\alpha .   \tag{3}
$$
另将 $\alpha$ 取 1，保持高斯基准力与位移的交叉，直接有
$$
 |E\langle D(Z),R_j\rangle|
 \le \sqrt{\gamma\|M_j^*D(Z)\|^2\,P_{2j}(t)} .                       \tag{4}
$$
式 (3)、(4) 可独立选 t，均在同一联合律计算。

### 动量求和

记 $F_{j,m}(k,I;J)$ 为 $M_j$ 的有序 Wick 核。令 $F_{0,m}$ 对应 $D(Z)$，其空位移权为 1。定义
$$
 A_{j,m,s}(u)=\sum_{k,I,J}
    |F_{j,m}(k,I;J)|^2\,1_{\sum I+\sum_{\ell\le s}J_\ell=u}.
$$
保留所有有序腿，此处没有额外 $m!$。对 $(i,j)$ 取 $(1,1),(2,2),(1,0),(2,0)$。乘积 $M_i^*M_j$ 共享输出 k，两组高斯腿作 h 对缩并后，还有 $m-h,n-h$ 条自由高斯腿。共享 k 与缩并动量固定时，$u=k-\sum J_{\rm contracted}$ 在两侧相同。对每组自由槽在共享指标上 Cauchy，再投影到对称 Wick 核，得到第 d 阶的 Frobenius 核范数上端
$$
 a_d=\sum_{m+n-2h=d}\binom mh\binom nh h!
 \left(\sum_u A_{i,m,m-h}(u) A_{j,n,n-h}(u)\right)^{1/2}.           \tag{5}
$$
对于 $M_jM_j^*$，共享位移组及缩并腿，应分别把两处的第三下标换为 h，因为 $k-\sum J_{\rm free}=\sum I+\sum J_{\rm contracted}$。实 Fourier 的共轭与反号使这两个表达式用同一动量表。

在 (4) 中 (5) 直接给 $\gamma\|M_j^*D(Z)\|^2\le\sum_d d!a_d^2$。在 (3) 中对两种乘积分别计算后取小。由 $\|M\|_{\rm op}^2\le\|M^*M\|_{\rm HS}$ 以及同样的另一顺序，
$$
 \gamma\|M_j\|_{\rm op}^{2r}\le E\left(\sum_d a_d\,\mathrm{He}_d(N)\right)^r,
 \quad N\sim N(0,1).
$$
依据是 [force_cv 的 Wick 图界](../force_cv/PROOF.md) 第 2 节。偶数 r 下展开 Frobenius 范数幂，每一图的高斯边和矩阵边均连接不同顶点，收缩时将两个顶点间的全部公共边一起做 Cauchy，重复后上端为顶点核范数乘积。标量 Hermite 矩正好保留相同的图数。[tight.py](tight.py) 以一维 Hermite 乘法先算 $r/2$ 次幂，再做阶乘加权平方和。

### 三次位移

第三项的核无高斯腿。令 $w_I=1+t\sum_{i\in I}K_i/3$，
$L_k=\sum_{\sum I=k} 1/(36w_I)$。各输出所用位移组互不相交。加权 Cauchy 给
$$
 E\|R_3\|^2\le\max_k L_k\,P_6(t),\qquad
 |E\langle D(Z),R_3\rangle|\le
 \sqrt{P_6(t)\sum_k L_k\,\gamma|D_k|^2}.
$$
后者对全部 I 一次使用 Cauchy。单输出的高斯能量就是 $\sum_m m!\,A_{0,m,m}(k)$。

## 3　结果和误差范围

|j|式 (3) 用 $(r,t)$|$\|R_j\|_{L^2}$ 上端|交叉项用 t|交叉绝对上端|
|---|---|---:|---:|---:|
|1|$(2,2.2)$|1.219104|.67|1.288697|
|2|$(6,12)$|.609004|5|.340794|
|3|确定核，8|.044493|8|.083361|

令 $C$ 为三项范数上端之和，$H$ 为三项交叉上端之和。直接使用三角不等式给 $\mu|D|^2\le17.476595$。改用
$$
 \mu|D|^2\le\gamma|D|^2+2H+C^2
$$
和[完整精度](checked.json)得到 (1)。只在产生位移的各项间使用三角不等式，不把 $E\langle D(Z),R_j\rangle$ 设为零。

[check.py](check.py) 对三次核用有序卷积，动量编码基数 32，各轴中间绝对值最多 9。每个 $1/q_i$ 由公分母 $\mathrm{lcm}(500q_i)$ 精确表示。$1/w_I$、正根和 Hermite 递推的非负量均用有理数或向上舍到 $10^{-24}$。正 n 次根用整数比较验证。 [audit.py](audit.py) 另按未分组的有序槽枚举，核对全部实际用到的动量表及 [回执](audit.json)，最高三次共 599,011 组合法输入。根目录执行

~~~powershell
python -B -X utf8 goal03_dynamic/density_score_bound/bound.py
python -B -X utf8 goal03_dynamic/density_score_bound/audit.py
~~~

仅 (1) 后两项使用物理速度下端。所有结果沿用相应上游证书的风险条件。没有新增样本、轨迹、截断项或离散积分。没有转移到原制备律和离散步长，未估计 $\gamma|\nabla r_\mu|^2$，未判定 Gate D。
