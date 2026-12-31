# 任意长度三角窗与一族无折扣有限窗的严格正响应

承接[复频圆盘](DISK_ZH.md)，使用同一真实半群和同一 $c_0\in(.39,.5)$。固定实际质量 $\beta=-\tau\in[0,.234]$，$z=E\int X^2,\ r=2z/9$。设 $P(t)=e^{-\beta t}F_t,\ Q(t)=e^{-\beta t}A_t$。这里 P 是外场脉冲经指数加权的结果，Q 是主动脉冲经同样加权的结果。

**结论。** 对所有充分大盒、任意 $T>0$，令
$$
 f_T=\int_0^T(1-t/T)P(t)\,dt,\qquad a_T=\int_0^T(1-t/T)Q(t)\,dt .
$$
则
$$
 \boxed{\quad f_T\ge\frac{T}{2+rT},\qquad
       |a_T-c_0 f_T|\le \sqrt{11/20}\ c_0 f_T,\qquad
       a_T>.1f_T.\quad}                                       \tag{1}
$$
因此对任意非零、连续、非负、凸且紧支撑于 $[0,\infty)$ 的权 k（凸性只在半轴要求），都可取
$$
 \int_0^\infty k(t)Q(t)\,dt>.1\int_0^\infty k(t)P(t)\,dt>0 .
$$
一个只用**原无折扣响应曲线**的应用是，对任何 $m>1$ 及 $\beta T\le m-\sqrt m$，
$$
 \boxed{\quad
 \int_0^T(1-t/T)^m A_t\,dt>
 .1\int_0^T(1-t/T)^m F_t\,dt
 \ \ge\ \frac{.2 T}{(m+1)(2+rT)} .
 \quad}                                                       \tag{2}
$$
例如 $m=4$ 可涵盖整个质量窗的 $T\le 8.54$。$m=9$ 则涵盖 $T\le25.6$。对固定正 $\beta$ 而令 $T\to\infty$，(2) 要求 m 随之增长，因而不将它当成静态正性证明。

## 1. 长窗用平均向量的末端能量

采用前篇 $\mathcal E_f$ 与度量 M。置
$$
 v(t)=\int_0^t e^{-\beta s}u_s ds,\qquad
 p(t)=E\int v(t)=\int_0^t P(s)ds,\qquad
 \bar v=\frac1T\int_0^T v(t)dt .
$$
$\bar v$ 的两个平均响应正是 $f_T,a_T$。向量满足 $\dot v=(L+Db^*-\beta)v+e_0,\ v(0)=0$。前篇 (5) 的时域能量及常数方向方程给
$$
 \tfrac12\tfrac d{dt}E\langle v,Mv\rangle+\mathcal E_0(v)\le p,\quad
 E\int X^2 v=6(1-\dot p).
$$
记 $y=p(T)/T$。时间 Jensen 及末端 $E\langle v(T),Mv(T)\rangle\ge p(T)^2$ 给出
$$
 \frac{(1-y)^2}r\le \mathcal E_0(\bar v)\le f_T-T y^2/2 .
$$
第一步用 $C=1/8$ 和 $E\int X^2\bar v=6(1-y)$。对 y 作平方配方立即有 $f_T\ge T/(2+rT)$。按 $f=2/3$ 再平移一次，
$$
 \mathcal E_f(\bar v)
 =\mathcal E_0(\bar v)-f_T(1-y)+r f_T^2/4
 \le (r/4+1/(2T)) f_T^2 .
$$
[前篇式 (7)–(8)](DISK_ZH.md) 的四槽 Cauchy 适用于任意向量，且其 $\mathcal J$ 满足 $\mathcal J r/4\le c_0^2/4$。因此
$$
 |a_T-c_0 f_T|^2\le\tfrac14(1+2/(rT))c_0^2 f_T^2 .
$$
当 $rT\ge5/3$ 时系数至多 $11/20$。

## 2. 短窗用原脉冲的局部估计

若 $rT\le5/3$，前篇第 4 节给 $1\ge P(t)\ge(1-rt/2)/(1+rt/2)>0$ 对 $0\le t\le T$。在任一 $0<s\le T$，其区间均值至少
$$
 \frac{2\log(1+rs/2)}{rs/2}-1\ge\frac{12}5\log(11/6)-1>5/11 .
$$
最后一步用 $\log(11/6)>2\sum_{i=0}^3(5/17)^{2i+1}/(2i+1)$。由前篇 (9) 和 $P^2\le P$ 得
$$
 \left|\int_0^s (Q-c_0 P)\right|\le (c_0/2)\sqrt{s\int_0^s P}
 \le\sqrt{11/20}\ c_0\int_0^s P .
$$
对 s 在 $[0,T]$ 平均，完成 (1)。末句用 $.39(1-\sqrt{11/20})>.1$。

## 3. 凸权混合

凸权按分布二阶导数分解为 $k(t)=\int (1-t/S)_+\,S\,k''(dS)$，非负测度总量为 $k(0)$。所以 (1) 可用相同常数作正混合。取 $k(t)=e^{\beta t}(1-t/T)_+^m$，二阶导数的符号由 $(m-\beta(T-t))^2-m$ 决定，端点一阶导数连续。所设条件保证非负。再用 $S\le T$ 和 $\int S^2 k''(dS)=2\int k\ge2T/(m+1)$ 即得 (2)。全程没有模拟或读取确认集。
