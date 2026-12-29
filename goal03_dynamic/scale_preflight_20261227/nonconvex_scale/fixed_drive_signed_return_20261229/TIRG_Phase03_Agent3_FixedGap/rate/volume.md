# 原三维连续稳态在正帧距上的双侧转移核界

**用途。** 在真实物理驱动下，把两段电影拼接时的最坏对数密度损失压到 $O(R^3)$，包含负质量、全部相互作用和原锐球。这个量按体积增长。它不需要把小集概率的倒数当成长时间误差系数。它仍比待证的五帧方向信息大，不能直接判定临界检测成本。

## 1　结论与物理包络

使用工程时间，场坐标为实正交 Fourier 基，空间体积归一，$R\ge3$，真实维数 $N\asymp R^3$。场与坐标记 $\phi,x$。$P$ 为原锐球投影。真实扩散为
$$
 L=\Delta+b\cdot\nabla,\quad
 b=-\nabla U+B,\qquad
 U=\tfrac12 x^\top(K+r)x+\tfrac u{24}\int\phi^4-H_0 x_0,\quad
 B=gP|\nabla_{\rm sp}\phi|^2,\quad K_k=9|k|^2.
$$
包含 $u=R/3,\ g=\pm .02\sqrt{3/R},\ H_0=0$。只需 $u\asymp R,\ |r|\le C R^2,\ |g|\le C R^{-1/2},\ |H_0|\le C R^{5/2}$。这是包络假设，没有校准实际临界质量。若后续临界轨道超出包络，需另行估计。记 $p_t(x,y)$ 为转移密度，$\rho$ 为真实主动稳态密度，均相对 $N$ 维 Lebesgue 测度。

**定理。** 对任何常数 $a>0$，存在只依赖 $a$ 和上述包络常数的 $C_a$，使所有 $h\ge a/R^2$ 同时满足
$$
 \boxed{\quad e^{-C_a R^3}\ \le\
 \frac{p_h(x,y)}{\rho(y)}
 \ \le\ e^{C_a R^3} .\quad}                                      \tag{1}
$$
足以在 $\rho\otimes\rho$ 几乎处处成立的意义下理解。原 $h=.004$ 可取 $a=.036$。这个结论关于真实正帧距采样，不是离散 MH 核的结论。

证明分四步。先给前向指数回落，再构造两种有限时间热核估计，用它们建立反向指数回落，最后只在中间短时间段支付密度比。整个证明没有以被动密度代替 $\rho$，不需要反向漂移的逐点分数界。

## 2　前向回落

记
$$
 W=\|\phi\|_{L^4_{\rm sp}},\qquad A=U+C_0R^3\asymp R^3+RW^4,\qquad D=\nabla A .
$$
下文 $C,c$ 可依赖包络和 $a$，与 $R$ 无关。取 $C_0$ 足够大使 $A\ge R^3$。已有四次能量估计（joint 包内 prior/prior/prior/prior/thermal/score.md 第 1 节）用到的逐点界为
$$
 |x|^2\le W^2\le C A/R^2,\quad
 |D|^2\ge c\sqrt R A^{3/2}-CR^5,\quad
 |B|^2+|\Delta A|\le \epsilon |D|^2+C_\epsilon R^5,\qquad
 \operatorname{div} B=0.                                         \tag{2}
$$
简证如下。$x\cdot D\ge cRW^4-CR^3$。当 $W$ 大于适当常数倍 $\sqrt R$ 时除以 $|x|\le W$ 得第二式。$|\Delta A|\le C(R^5+R^4W^2)$ 来自实正交基 $\{e_i\}$ 的点态和 $\sum_i e_i^2=N$。带限函数 $L^4$ Bernstein 界及投影的二范收缩给 $|B|^2\le C R^3 W^4$，这两项用 Young 即得。主动项散度正比于 $\int\nabla_{\rm sp}\phi\cdot\nabla_{\rm sp}\sum_i e_i^2=0$。所有固定盒有非爆炸、光滑正转移密度和唯一光滑正稳态，分别由四次耗散及有限维非退化加性噪声得到。

对 $V=e^{A/2}$，
$$
 LV/V=\tfrac12\Delta A-\tfrac14|D|^2+\tfrac12 B\cdot D
 \le C R^5-c\sqrt R(\log V)^{3/2}.
$$
对任一 $V\ge1$ 满足同形不等式的非爆炸扩散都有
$$
 \sup_x P_s V(x)\le e^{C_\lambda R^3},\qquad s\ge \lambda/R^2\quad(\lambda>0).     \tag{3}
$$
确实，$m(t)=E_x V(X_t)$ 满足 $m'\le CR^5m-c\sqrt R\,m(\log m)^{3/2}$，用了 $v(\log v)^{3/2}$ 在 $v\ge1$ 的凸性。可先对 $e^{-CR^5t}V$ 加上负漂移的积分补偿，得到非负局部超鞅。用 Fatou 和 Markov 性给出任意两时刻之间的积分不等式，乘上积分因子后的期望为非增函数，故可作有界变差意义的标量比较，向下跳变只会改善上界。对于 $\log m$ 大于 $C'R^3$ 的区间，比较方程的导数至多 $-c'\sqrt R(\log m)^{3/2}$，从无穷大出发的上界为 $C/(Rt^2)$。于是 (3) 成立，特别 $\int e^{A/2}\rho\le e^{CR^3}$。

## 3　一个短时段上的两种核估计

固定 $s=\lambda/R^2$，$\lambda=\min(a/3,1)$，故 $3s\le h$。证明
$$
 R^N e^{-C(A(x)+A(y))}\ \le\ p_s(x,y)\
 \le R^N e^{C R^3+(A(x)-A(y))/2}.                              \tag{4}
$$
保留 $R^N$ 是为了在除以稳态密度时相消，避免多付一个 $\log R$。

### 3.1　上界

以 $e^{-A/2}$ 共轭，
$$
 e^{-A/2}L e^{A/2}=\Delta+B\cdot\nabla+
  \tfrac12\Delta A-\tfrac14|D|^2+\tfrac12 B\cdot D .
$$
减去 $CR^5$ 使标量势非正。先在大球上用零边值。因为 $B$ 无散，正向和 Lebesgue 伴随都保正、在一范收缩，且二范平方导数至多 $-2\|\nabla f\|_2^2$。

维数因子可直接跟踪。对零延拓的 $f$ 按 Fourier 半径 $l$ 切开，
$$
 \|f\|_2^2\le (Cl/\sqrt N)^N\|f\|_1^2+l^{-2}\|\nabla f\|_2^2 .
$$
这里用 $N$ 维单位球体积至多 $(C/\sqrt N)^N$。将首项调到左侧的一半，得
$\|\nabla f\|_2^2\ge c N\|f\|_2^{2+4/N}\|f\|_1^{-4/N}$。故初值一范不超过 1 时，二范平方不超过 $(C/t)^{N/2}$。在 $s/2$ 处复合正向与对偶界，核上端为 $(C/s)^{N/2}$。恢复势与共轭，再让吸收球穷尽，即得 (4) 上端。

### 3.2　下界所用的确定曲线

直接按直线跨接高场可能误用 $L^6$ 一致上端。这里先沿真实四次势的梯度下降。存在从 $x$ 到 $y$ 的绝对连续曲线 $z$，令 $A_* = A(x)+A(y)$，满足
$$
 \sup_{0\le t\le s} A(z_t)\le C A_*,
 \qquad \int_0^s (|\dot z_t|^2+|D(z_t)|^2)\,dt\le C A_* .        \tag{5}
$$
在前半程从 $x$ 按 $\dot z=-D(z)$ 走到某个 $t_0\in[s/8,s/4]$。由势能下降可选 $|D(z_{t_0})|^2\le 8 A(x)/s$。其余前半程从 $v=z_{t_0}$ 匀速到 0，速度平方积分至多 $4|v|^2/s\le C A(x)$。在 $\alpha v$ 处，
$$
 D(\alpha v)=\alpha^3 D(v)+(\alpha-\alpha^3)(K+r)v-(1-\alpha^3)H_0e_0,\qquad 0\le\alpha\le1 .
$$
所以此段梯度平方至多 $C R^2 A(x)$。后半程反放从 $y$ 出发的同样构造，即得 (5)。

### 3.3　下界

记 $\zeta_t$ 为协方差 $2(\min(t,t')-tt'/s)I$ 的零端点 Brownian 桥，$Z_t=z_t+\zeta_t$。以无漂移路径为基准，未按端点归一化的 Girsanov 对数权重是 $\int b\cdot dX/2-\int |b|^2dt/4$。条件于终点 $y$ 后，对该指数权重在自由桥下取平均即为转移密度与自由热核的比。换到 $Z$ 的桥律，平移熵为 $\tfrac14\int |\dot z-(y-x)/s|^2dt$。与自由热核端点代价合并，Jensen 给出
$$
 \log\{p_s(x,y)(4\pi s)^{N/2}\}
 \ge -\tfrac14\int|\dot z|^2dt+
 \tfrac12 E\int b(Z_t)\cdot dZ_t-\tfrac14 E\int|b(Z_t)|^2dt .    \tag{6}
$$
为避免桥上 Girsanov 的歧义，可先在无条件 Brownian 路径上局部化，用非爆炸移除，再按终点取条件期望。Itô 积分在桥上可用左和极限，至 $s$ 的桥漂移一范可积。对每个固定初点、几乎所有终点即足够。确定平移具有有限能量，故同一版本可用。也可以先写 Stratonovich 积分再扣掉散度。桥漂移为 $\dot z-\zeta/(s-t)$，由逐时 Gaussian 分部积分，
$$
 E\int b(Z_t)\cdot dZ_t
 =\int E[b(Z_t)\cdot\dot z_t]dt-\int(2t/s) E\operatorname{div} b(Z_t)\,dt .
$$

实空间每点的桥场方差至多 $C Ns\le CR$。故 $E\|\phi_{Z_t}\|_4^4\le C(A_*/R+R^2)$，由 (2) 证明中的具体上界，
$E(|\Delta A(Z_t)|+|B(Z_t)|^2)\le C R^2 A_*$。线性漂移的噪声增量二矩至多 $CR^4Ns\le CR^5$。对三次项，先在实空间做差，再用投影二范收缩，
$$
 u^2 E\|P(\phi_{Z_t}^3-\phi_{z_t}^3)\|_2^2
 \le C R^2\left(R\|\phi_{z_t}\|_4^4+R^2 |z_t|^2+R^3\right)
 \le C R^2 A_* .
$$
因此用 (5)，$E\int (|b(Z_t)|^2+|\operatorname{div}b(Z_t)|)\,dt\le C A_*$。代入 (6) 给出 (4) 下端。没有用硬投影的六范有界性。


## 4　反向回落与双侧比较

对 (4) 的 $x$ 变量用 $\rho$ 积分。上端用 (3)，下端用 $\rho(A\le C R^3)\ge1/2$。因此
$$
 R^N e^{-C A(y)}\le \rho(y)\le R^N e^{C R^3-A(y)/2}.             \tag{7}
$$
真正的平稳伴随满足 $L^\dagger f=\rho^{-1}L^*(\rho f)$，$*$ 表示 Lebesgue 伴随。使用
$$
 V_-(y)=e^{C_1R^3}R^N e^{-A(y)/4}/\rho(y).
$$
由 (7) 选 $C_1$ 可使 $e^{A/4}\le V_-\le e^{C A}$。于是
$$
 \frac{L^\dagger V_-}{V_-}
 =\frac{L^*e^{-A/4}}{e^{-A/4}}
 =\tfrac34\Delta A-\tfrac3{16}|D|^2+\tfrac14 B\cdot D
 \le CR^5-c\sqrt R(\log V_-)^{3/2}.
$$
全程不需求 $\nabla\log\rho$ 的大场符号。平稳反放是非爆炸的，从 $\rho$ 几乎每个点启动都可以停时使用上式，故 (3) 同样给
$\operatorname{ess\,sup}_y P_s^\dagger V_-(y)\le e^{CR^3}$。

写 $k_t(x,y)=p_t(x,y)/\rho(y)$。由 (4) 和 (7)，
$$
 e^{-C(A(u)+A(v))}\le k_s(u,v)\le e^{C R^3} e^{A(u)/2}V_-(v).
$$
三段复合得
$$
 k_{3s}(x,y)=\int P_s(x,du)P_s^\dagger(y,dv)\,k_s(u,v).
$$
上端由两向 (3) 给出。下端只积 $A(u),A(v)\le C R^3$，两个独立积分各至少保留一半概率，得 $e^{-CR^3}$。更长时间在前面再接任意正向核即证 (1)。

## 5　为什么这条界适合长片

对相邻、无重叠的 $m,n$ 帧，固定驱动下的真实正片概率分别记作 $P_m,P_n$，长片记为 $P_{m+n}$。无论有没有仪器噪声，均有
$$
 e^{-B_R}\le r_{m,n}=\frac{dP_{m+n}}{d(P_m\otimes P_n)}\le e^{B_R},\qquad
 B_R=C_a R^3 .                                                    \tag{8}
$$
确实，两段独立平稳隐藏路径拼在一起时，唯一需要修正的因子是前段末态和后段首态之间的 $k_h$。在两段原读数下取条件期望即可。倒片 $(Q_m,Q_n,Q_{m+n})$ 同样成立。$B_R$ 可以换为两种放映的实际拼接对数密度比的任何共同上端。

(8) 仍允许原始概率比指数大。用于马尔可夫链的再生等待时间时，最坏估计会损失 $e^{B_R}$。在本包 rate.md 的信息率证明中，只会付 **$B_R$ 本身**。这条体积上界未做常数优化，也不等于临界信号的大小。
