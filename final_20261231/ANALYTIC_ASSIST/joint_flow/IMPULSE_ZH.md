# 全负质量窗逐时主动脉冲的无条件严格正性

沿用[复频圆盘](DISK_ZH.md)的原 M1、真实半群、原尖球、零外场、$0\le\beta=-\tau\le.234$。$F_t=E\int\partial P_t q$，$A_t=E\int |\nabla X|^2\partial P_t q$ 均为真实无折扣脉冲。对每个充分大盒，
$$
 \boxed{\qquad 0\le t\le .23\quad\Longrightarrow\quad
 F_t>.68,\qquad A_t>.008 .\qquad}
$$
此处逐时严格为正，故任意非零有限非负测度在这个时间段上积分也为正，包括任意离散采样。没有证明长时逐时正性或固定正 $\beta$ 的无折扣静态符号。

## 1. 把时间导数作为第二条同质解

写 $z=E\int X^2,\ r=2z/9,\ G=E\int |\nabla X|^2$。由[联合矩窗](../fixed_bias/CLOCK_GAP_ZH.md)式 (2) 及[复频圆盘](DISK_ZH.md)第 1 节，
$$
 .23<r<1.6,\qquad .3459<G<.5,\qquad
 d=E\int X^4-z^2\le 8.86+15.75r.
$$
令 $w_t=e^{-\beta t}\partial P_t q$，$P(t)=e^{-\beta t}F_t,\ Q(t)=e^{-\beta t}A_t$。字母 P 有时间参数时指这个标量，无参数时指空间投影。由复频圆盘第 4 节，
$$
 \int_0^t|P'|^2\le r(1-P(t)^2)/2,\qquad
 P(t)\ge (1-rt/2)/(1+rt/2)>.68
$$
在所述时间段成立。故首式右端可再以 $r^2t/(1+rt/2)^2$ 上包。

时间导数 $v_t=w'_t$ 满足同一齐次折扣方程。固定盒上可直接用
$v_t=e^{-\beta t}\partial P_t[(L-\beta)q]$，初始观测是多项式。于是
$$
 v_0=-PX^2/6+2aKX,\qquad P'(0)=-z/6,
 \qquad M_{v_0}-|P'(0)|^2\le (\sqrt d/6+.441)^2=:B.
$$
这里 $M_v=E\langle v,(I-K/4)v\rangle$。用了 $K$ 消常数、$E\|KX\|^2\le G$ 及 $2a\sqrt G<.441$。对 v 用复频圆盘第 2 节的时域式，折扣使净质量为零，保留初始费用并丢弃非负末端费用，得
$$
 \int_0^t \mathcal E_{2/3}(v_s)ds\le
 \frac B2+\frac r4\int_0^t|P'|^2 .
$$
因此复频圆盘的实向量对偶式和时间 Cauchy 给
$$
 \left|Q(t)-G-c_0(P(t)-1)\right|^2
 \le t\mathcal J\left[\frac B2+\frac{r^3t}{4(1+rt/2)^2}\right].
$$

## 2. 保留对偶检验的平移长度

由复频圆盘式 (8) 及其[脚本](check_disk.py)每行的长度 $.94\le\ell\le1.02$，有
$$
 \mathcal J\le \ell c_0-\ell^2r/4\le
 m/2-m^2r/4=:J(r),\qquad
 m=\max(.94,\min(1.02,1/r)).
$$
这是对 $\ell/2-\ell^2r/4$ 在允许区间取最大值，$J(r)$ 递减。利用 $c_0<.5$，得到
$$
 Q(t)\ge .3459-\frac{rt}{2+rt}
 -\sqrt{t J(r)\left[\frac B2+\frac{r^3t}{4(1+rt/2)^2}\right]} .
$$
右侧的减项在本段均随时间递增。[有理数脚本](check_impulse.py)取 $t=.23$，将 $[.23,1.6]$ 按百分位分段，$J$ 用左端，其余减项用右端，根号上舍入至百万分位，137 段严格大于 .008。乘回 $e^{\beta t}\ge1$ 即得原脉冲结论。无新增物理积分或确认集访问。
