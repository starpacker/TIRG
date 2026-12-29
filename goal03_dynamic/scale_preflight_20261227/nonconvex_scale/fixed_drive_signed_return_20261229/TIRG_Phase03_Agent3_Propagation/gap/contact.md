# 原 A 五帧四腿差分与严格负的有限时间接触项

沿用前包 gap/curvature.md、gap/score.md 的真实连续稳态 $R=3,r=u=1,H_{\rm ext}=0$，物理驱动 $g\beta$，$h=.004$。记 $a=(1,0,0), e=(0,1,0), b=a+e,c=b+e$，$i=c,j=-b,k=i+j=e$，$H=X_a X_{-b}$，$x=X_e$。这里 $H$ 是测试函数。$[g^n]$ 含 $1/n!$。本文给一个完全由原 A 五帧构成的反序奇测试 $\mathcal D$，满足
$$
 [g^2]E_g\mathcal D=\mathcal C+\mathcal R,\qquad
 \boxed{\mathcal C<-.71647.}
$$
$\mathcal C$ 在原时距严格成立，$\mathcal R$ 是有号普通积分，已消去各时间排序扇区的常量。只要 $\mathcal R\le .71647$ 即排除五帧全消。本文尚未证明该不等式。隐藏三角已在整段固定物理时间上付价。

## 1. 五帧测试及对角分布项

设 $\lambda=35,z=\lambda h,w=z/\sinh z$，
$\phi(v)=\sinh(zv)/\sinh z$，$\chi_m(t)=\phi((1-|t/h-m|)_+)$，$m=1,2,3$。取
$$
 Z_{p,m}=\frac{w}{h}\{X_p((m-1)h)-2\cosh(z) X_p(mh)+X_p((m+1)h)\},
 \qquad D_{mn}=Z_{i,m} Z_{j,n}-Z_{i,n} Z_{j,m}.
$$
令 $H_n=H(X(nh))$，第 3 节定义 $\eta$。实际测试为
$$
 \mathcal D=\frac1{2w}\Re\{(D_{12}+D_{23}) H_2-D_{13}(\eta H_0+H_2+\eta H_4)\}.
$$
倒放变号。去掉已知增益，逐项替换成原相机读数不改变均值，因为没有相反动量配对，重复 $-b$ 同向圆复噪声二次矩为零。隐藏 $x$ 没有被用作实测输入。

写 $L=L_g$，$b_p=L X_p$，$d_p=\partial_{X_{-p}}$，$M_p$ 为乘 $X_p$，定义
$$
 C_p=[L,M_p]=b_p+2d_p,\qquad Q_p=[L,C_p]-\lambda^2 M_p
  = (L b_p-\lambda^2 X_p)+2\sum_l(d_l b_p-d_p b_l)\partial_{X_l}.
$$
括号中的函数作乘法算子。按时刻从小到大排列算子，间隙插入真 $P_t^g$，最左作用 $\mu_g$，最右作用常数 1。记
$G_g(t,s;u)=\Re\langle Q_i(t)Q_j(s)H(u)\rangle_g$，$H$ 也作乘法。

对相关 $\langle M_i(t) M_j(s) H(u)\rangle_g$ 先作用 $\partial_t^2-\lambda^2$ 再作用 $\partial_s^2-\lambda^2$。离开碰撞面就是 $G_g$（取实部）。第一步没有接触项，因为 $M_i,C_i$ 都与 $M_j,H$ 对易。第二步穿过 $H$ 也一样。穿过 $s=t$ 有分布项
$$
 \langle [Q_i,C_j](t) H(u)\rangle_g\delta(s-t)
 +\langle [Q_i,M_j](t) H(u)\rangle_g\delta'(s-t).
$$
这直接来自右极限减左极限，撇号是对 $s$ 求导。固定 $t$ 后分段积分 $s$，$t=u$ 是零测集，没有三重接触项。全部运算可逐扇区积分分部，固定有限时间窗的多项式矩和流变分界见前包 curvature.md 第 1、6 节。将 $(\partial_t^2-\lambda^2)\chi_m$ 视为三点原子测度恰给 $Z_{p,m}$。帽函数在节点的导数跳跃只影响零测的 $t$。这些恒等式对任意 $H_n$ 成立。

设 $K_{mn}(t,s)=\chi_m(t)\chi_n(s)-\chi_n(t)\chi_m(s)$。对角 $K_{mn}(t,t)=0$ 消掉整个 $[Q_i,C_j]$ 项。保守漂移 Jacobian 对称，故
$$
 [Q_i,M_j]=2(d_j b_i-d_i b_j)=4g(K_j-K_i) X_{i+j}=-108g x,
 \qquad K_p=9|p|^2.
$$
$\partial_s K_{13}(t,t)=0$，$\partial_s(K_{12}+K_{23})(t,t)=w/h$ 在 $(h,3h)$ 几乎处处成立，外面为零。故
$$
 \mathcal C=108\frac1{2h}\int_0^h(Y_x(t)+Y_H(t))dt,
 \qquad Y_X(t)=[g]\Re\mu_g(Y P_t^g X),\quad (X,Y)=(x,H)\text{ 或 }(H,x).
$$
普通余项为
$$
 \mathcal R=\frac1{2w}\iint\left\{(K_{12}+K_{23})G(t,s;2h)
 -K_{13}\left[\eta G(t,s;0)+G(t,s;2h)+\eta G(t,s;4h)\right]\right\}dt\,ds,
 \quad G=[g^2]G_g .
$$

## 2. 负接触项的严格时间延拓

取 $X\mapsto X-42g\mathbf e_0$，漂移一阶项 $V=\beta-42(\mathbf e_0+\Pi\phi_{\rm field}^2/2)$，$B=V\cdot\nabla$，被动 $A=-L_0$，$T_t=e^{-tA}$。使用前包的真实平移后一阶密度分数 $s$，$\|s\|_2<17.614,\|s\|_4<57$，比较高斯 $\gamma$ 精度 $m_p=K_p+5/2$，$d\mu/d\gamma\le9.665$。单独重算前包式 (4) 的试探，右端只取 $54\Re X_a X_e X_{-b}$，加强的代价见 density.md，计算见 static_e.cpp 和 static_e.txt。得到
$$
 -2.631<216 U<-1.867,\qquad U=Y_x(0)=Y_H(0)=\Re\mu(s H x).
$$
实部的立方对称平均不改变测试期望。因 $\Gamma(H,x)=0$，真平稳性给 $Y_x'(0)+Y_H'(0)=0$。

对任一槽 $X$ 记 $q_X$ 为各腿 $m_p$ 之和，$R_X=(A-q_X)X$。对另一槽 $Y$，令 $S_t=\int_0^t T_v B T_{t-v}\,dv$。真实弱一阶响应给
$$
 (\partial_t+q_X)Y_X(t)
 =\Re\{-\mu(sY T_t R_X)-\mu(Y S_t R_X)+\mu(Y T_t BX)\}.
$$
右端与其在零时的差绝对值不超过 $t E_X$，其中
$$
 E_X=\|sY\|_2\|A R_X\|_2+
       \|Y\|_4\|V\|_4\|\nabla R_X\|_2+
       \|A Y\|_2\|B X\|_2.
$$
这用到 $L^4$ 的 Markov 收缩、$\|\nabla T_t R\|_2\le\|\nabla R\|_2$ 及被动自伴性。在 $X=x$ 时由零时式有
$|Y_x'(0)|\le L=q_x|U|+\|sH\|_2\|R_x\|_2+\|H\|_2\|Bx\|_2$。
积分标量方程，两槽斜率相消，差异指数核用 $|e^{-q_xt}-e^{-q_Ht}|\le t|q_x-q_H|$，于是
$$
 \left|\frac{\mathcal C}{108}-U\right|
 \le\frac{h^2}{12}(E_x+E_H+|q_x-q_H|L)
 <.0020095.
$$
transfer.py 以有理上界给括号小于 $1507.2$，并直接检验 $\mathcal C<-.71647$。

**各范数的复算。** 记 $a_p=K_p+1$。一次坐标有 $\|X_p\|_2^2\le 1/a_p$。对 $X_p^2,H$ 用偶函数的白化谱隙 2 得 $\|X_p\|_4^4\le2/a_p^2$ 及 $\|H\|_2^2\le1/(a_a a_b)$。$H$ 的四范用 $9.665\gamma |H|^4$。$V$ 逐行四矩由前包 score.py 的二次型迹公式算出，向量四范用平方后的 Minkowski，$BH$ 用乘法法则与 Hölder。

对 $n$ 腿槽 $Y$，置 $T=\sum m_p |X_p|^2$（仅本槽各腿）。在 $\gamma$ 下 $T$ 是 $\mathrm{Gamma}(n,1)$，并且
$$
 n^n\left(\prod m_p\right)\|sY\|_2^2
 \le 17.614^2 d^n+57^2\sqrt{9.665\,\gamma[(T^n-d^n)_+^2]} .
$$
对 $d=1,\ldots,41$ 取最小值。脚本对移位 Gamma 尾逐项积分并用 $e>2.718$。

$R_X$ 由各腿替换 $X_p\mapsto (\sum m_l^{-1}/2-3/2)X_p+(:\phi_{\rm field}^3:_\gamma)_p/6$ 得到，另一个乘子与 Wick 字间的收缩全保留。合并每个 Wick 多重集的系数，将该项高斯二范平方乘其 OU 精度和的 $j$ 次幂后相加，记为 $u_j$。则
$$
 \|R_X\|_2^2\le9.665u_0,\quad\|\nabla R_X\|_2^2\le9.665u_1,
 \quad\|A R_X\|_2^2\le9.665\left(u_2+2(n+2)\sum m_p^{-1}u_1\right).
$$
最后一式由 Bochner 等式，Hessian 平方与线性势的项在高斯下由 $u_2$ 控制。四次势余项为 $\frac12\int \phi_{\rm field}^2|\nabla R_X|_{\rm field}^2$。各空间点的梯度场多项式度数至多 $n+1$，乘一个方差 $\sum m_p^{-1}$ 的高斯线性泛函在此域的二范代价至多 $(\sqrt{n+1}+\sqrt{n+2})\sqrt{\sum m_p^{-1}}$，由归一化 Hermite 升降公式即得。空间积分用 Parseval。上述 $\sum m_p^{-1}$ 均遍历全部 123 模。

## 3. 普通积分的逐扇区消元

以下两时间先除 $h$。定义
$$
 A_* =\int_0^1\phi(v)dv=\frac{\cosh z-1}{z\sinh z},
 \quad J=\int_0^1 \phi(x)\int_0^{1-x}\phi(y)dy\,dx
 =\frac{\sinh(z)/2-(\cosh z-1)/z}{z\sinh^2 z},
 \quad B_*=2A_*^2-2J,\quad \eta=B_*/(4A_*^2).
$$
在 $t<s$ 上各 $K_{mn}$ 非负。双帽交叠区的行列式为 $\phi(s-t)$，其余区域只留正项。$K_{12}+K_{23}$ 在 $t<s<2$ 的质量为 $B_*$，因为左帽总质量 $2A_*$，中心帽左半质量 $A_*$，反序三角形各扣 $J$。$2<t<s$ 同值。$t<2<s$ 区域为 $4A_*^2$。$K_{13}$ 支持在跨区，质量 $4A_*^2$，故配合 $H_4,H_0,H_2$ 和上述 $\eta$ 精确消去三种顺序的常量。$s<t$ 同理。普通积分各取一边、每种顺序的质量除 $2w$ 后左右各小于 $.208416 h^2$，跨区小于 $.500001 h^2$，修正项等质量。按平稳性，$G$ 在每个顺序内只依赖两个相邻时间差，可直接比较同序的值。

**给定变化率时的费用。** 每个外侧扇区，若 $G$ 对两点间隔及旁观槽到最近点间隔的偏导绝对上限分别为 $L_r,L_u$，则修正后的该区至多
$$
 h^3(.255744L_r+.151702L_u).
$$
跨区对相邻两间隔分别至多 $.166803h^3$ 乘相应偏导上限。这里已经计入 $1/(2w)$。可逐个扇区使用，也可先减去共同常量再估振幅。

证明以左侧为例，$r=s-t,u=2-s$。原正测度记 $P$，质量 $B_*$。与修正侧独立耦合，即取 $t',s'$ 分别按中心 1 和 3 的帽归一化独立取值，$r'=s'-t',u'=4-s'$。有 $E r'=2,E u'=1$。由 $\phi(x)\le x$，$r'$ 在 $[0,2]$ 密度至多 $v^3/(24A_*^2)$，$u'$ 在 $[0,1]$ 至多 $v/(2A_*)$。用 $|r'-r|=r'-r+2(r-r')_+$ 及 $u$ 同式，分别得到未除 $2w$ 的费用
$$
 P(t+u)+P(r^5)/(240A_*^2),\qquad B_*-P(u)+P(u^3)/(6A_*).
$$
由 $wx\le\phi(x)\le x$ 及行列式公式，$P$ 介于线性帽测度 $P_0$ 的 $w^2$ 倍和一倍之间。直接积分得 $P_0(t)=3/8,P_0(u)=1/8,P_0(u^3)=1/30$，$P_0(r^5)=\int_{[0,1]^2}xy(1+x-y)^5dxdy+1/56$。跨区由两乘积密度组成，逐项耦合相同的外侧帽。另一坐标用单调耦合，中心半帽距中心的分布比外侧整帽更靠近中心，因为半帽密度递减、外侧整帽在 $[0,1]$ 质量仅一半且密度递增。每个坐标的费用至多 $2A_*^2-A_*w/3$，来自半帽距中心均值至少 $w/(6A_*)$。sectors.py 对上述常数作有理包围。这里没有验证真实偏导上界，故不推出 $\mathcal R$ 足够小。

## 4. 变换旁观槽时的接触误差

若将 $(D_{12}+D_{23})H_2$ 改成 $\sum_{m=0}^4 c_m(D_{12}H_m+D_{23}H_{4-m})$，仍除以 $2w$，附加任意反序奇的 $D_{13}$ 组合，接触项可先合并同距离的区间。设
$$
 W(v)=(c_1+c_2)1_{(0,1)}(v)+(c_0+c_3)1_{(1,2)}(v)+c_4 1_{(2,3)}(v),
 \quad J_X(d)=\int_d^3 W(v)e^{-q_Xh(v-d)}dv .
$$
逐段反射即有 $\mathcal C/108=\int W(v)(Y_x(hv)+Y_H(hv))dv/2$。代入第 2 节的标量方程并以 Fubini 合并核，得到
$$
 \left|\frac{\mathcal C}{108}-U\sum c_m\right|
 \le\frac{hL}{2}\left|\int_0^3 (J_x(d)-J_H(d))\,dd\right|
 +\frac{h^2}{2}\sum_{X=x,H} E_X\int_0^3 d|J_X(d)|\,dd.
$$
首项积分必须先相减才能利用斜率相消。特别是 $c_1+c_2=1,c_0+c_3=c_4=0$ 可不改动上面的负号证书，任意 $D_{13}$ 行也不影响该证书。

## 5. 复算

先前包的比较高斯、平移分数界是输入。局部复算命令如下，数值显示见同名 txt，C++ 须启用断言并使用 IEEE binary64。

```sh
g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math static_e.cpp -o /tmp/check_tirg_e
/tmp/check_tirg_e
python3 -B transfer.py
python3 -B sectors.py
```

## 6. 该差分族消去线性项的障碍

在第 4 节的行里，令 $c=\sum c_m$，所有 $D_{13}$ 项的有号系数和为 $b_0$。把时间除以 $h$。若消去每一排序扇区的常量，则特别要消去与旁观槽无关的 $\operatorname{sgn}(s-t)$。由第 3 节的面积，
$$
 2c(4A_*^2-2J)+4A_*^2 b_0=0 .
$$
现在测试同样与旁观槽无关的 $s-t$。由两帽质心，$t<s$ 的 $\int K_{mn}(s-t)$ 为 $4A_*^2(n-m)$。代入质量关系，再合并两半及 $1/(2w)$，得到
$$
 8A_*^2(c+b_0)/w = -8(A_*^2-J)c/w .
$$
sectors.py 给系数绝对值大于 1.667。故保留 $c=1$ 的静态接触强度时，不可能只靠调旁观槽权重同时消去所有分段线性函数。这个限制只适用于上述同一 $\lambda$ 的差分族。真实 $G$ 的斜率可能另有关系，仍可用动力学估计实际积分。
