# 负质量趋零窗内的无折扣半平面和任意时长三角响应

采用[复频圆盘](DISK_ZH.md)的原三维 M1、$\beta=-\tau\ge0$、全套记号与对偶代价。写 $V=R^3,\ \ell=1+\log V,\ z=E\int X^2,\ r=2z/9$。

**无条件结论。** 存在 $c>0$，对每个充分大盒及 $0\le\beta\le c\ell^{-2206}$，真实**无折扣**静态响应有
$$
 1<R_F<16.01,\qquad .195R_F<R_a<.75R_F.
$$
更一般地，对整个 $\Re\zeta\ge0$ 同时有
$$
 F(\zeta)\ne0,\qquad |A(\zeta)/F(\zeta)-c_0|\le c_0/2,
 \qquad \Re(1/F(\zeta))>\Re\zeta+.06248,
$$
其中 $.39<c_0<.5$ 与复频无关。对每个 $T>0$ 写
$$
 f_T=\int_0^T(1-t/T)F_t dt,\qquad a_T=\int_0^T(1-t/T)A_t dt .
$$
则
$$
 \boxed{\quad
 f_T\ge T/(2+1.001rT),\qquad |a_T-c_0 f_T|\le .71c_0 f_T,
 \qquad a_T>.113 f_T.
 \quad}                                                       \tag{1}
$$
将脉冲改为 $e^{-\beta t}(F_t,A_t)$ 时，(1) 适用于整个 $[0,.234]$，此时第一式的 $1.001$ 可改为 1。故[三角窗](FEJER_ZH.md)中常数 .1 可统一提升到 .113。以下的去折扣方法要求质量趋零，不覆盖固定 .15625 或 .234 的零频。

## 1. 用场 Poincaré 和得分迹分别吸收波动与确定方向

记 $\eta=.0001$。由[全态对数 Sobolev](../fixed_local/POLYLOG_ZH.md)在上述质量窗内有
$\operatorname{Var}(g)\le C\ell^{2206}D E\|\partial g\|^2$，$D=1/V$。所有本文用到的向量 u 均平移协变，因真实漂移、噪声、稳态均平移不变或协变，且源为常数方向。因此 $E u=Fe_0$，其中 $F=E\int u$。对 $M^{1/2}u$ 逐分量应用该式，$M=I-K/4$，即有
$$
 M_u-|F|^2\le C\ell^{2206}D E\|\partial u\|_{M,{\rm HS}}^2 .
$$
由复频圆盘第一节的得分迹估计 $|F|^2\le16\mathcal E_0(u)$，减小 c 后可令
$$
 \beta\le \eta/16,\qquad
 \beta M_u\le\eta\mathcal E_0(u),\qquad
 \beta(M_u-|F|^2)\le\eta\mathcal E_{2/3}(u).                   \tag{2}
$$
第三式使用平移不影响场导数费用。由原径向界，$z<4.49$，因为 $18\cdot4.19+18(\eta/16)7.2-(162-81a^2/4)\cdot.3459<4.49^2$。另有 $z\ge G>.3459$，故 $\sqrt r>.27$。

## 2. 全半平面

对真实复频解 $u=\partial(\zeta-L)^{-1}(q-Eq)$，记 $d=\Re\zeta\ge0$。原圆盘的式 (5)、(6) 中含 $d-\beta$ 的未丢项形式是代数恒等与能量不等式，适用于任意 $d\ge0$。由 (2) 得
$$
 (1-\eta)\mathcal E_0(u)\le\Re F-d|F|^2,
 \qquad (1-\eta)\mathcal E_{2/3}(u)\le r|F|^2/4 .
$$
若 $F=0$，则 $P(Xu)=0$，与常平移 $E\int X^2u=6[1-(\zeta-\beta)F]$ 矛盾。令 $H=1/F-(\zeta-\beta)$，故
$$
 \frac{1-\eta}{16}\le \Re H-\beta,\qquad
 (1-\eta)|H|^2/r\le \Re H-\beta .
$$
因此 $1/R_F\ge (1-\eta)/16$ 且 $1/R_F\le r/(1-\eta)<1$。由[原有理数脚本](check_disk.py)核验的严格余量及算术几何均值，
$$
 \sqrt{\mathcal J r/4}\le c_0/2-.0001<(c_0/2)\sqrt{1-\eta}.
$$
结合原对偶恒等式 $|A-c_0F|^2\le\mathcal J\mathcal E_{2/3}(u)$ 即得复频结论。按原圆盘第 2 节时域式先用 (2) 第三式再积分，真实脉冲亦有
$$
 \int_0^S|A_t-c_0 F_t|^2dt\le(c_0/2)^2\int_0^S F_t^2dt
 \qquad(S>0).                                                  \tag{3}
$$

## 3. 统一短窗和长窗

本节包括全质量的折扣版本，只需对折扣后的向量使用相同推导，所有方程中的净质量 $\beta$ 和吸收系数 $\eta$ 在该情形均置零。其 $r$ 和 $c_0$ 仍来自相应质量的实际稳态。

令 $v(t)=\int_0^t u_sds,\ \bar v=T^{-1}\int_0^T v(t)dt,\ y=T^{-1}E\int v(T)$。仿照[三角窗](FEJER_ZH.md)的末端能量和 Jensen，但先用 (2) 吸收净质量，保留常平移里的 $\beta f_T$，则
$$
 (1-\eta)(1+\beta f_T-y)^2/r\le(1-\eta)\mathcal E_0(\bar v)
 \le f_T-Ty^2/2 .
$$
所以 $f_T\ge0$，再对 y 作平方配方即得 $f_T\ge T/(2+rT/(1-\eta))$。平移后
$$
 \begin{aligned}
 \mathcal E_{2/3}(\bar v)
 &=\mathcal E_0(\bar v)-f_T(1+\beta f_T-y)+r f_T^2/4\\
 &\le (r/4+1/(2T))f_T^2+\frac{\eta}{1-\eta}f_T .
 \end{aligned}
$$
当 $x=rT\ge1.99$，因 $\mathcal J r\le c_0^2$，有
$$
 \frac{|a_T-c_0 f_T|^2}{c_0^2 f_T^2}
 \le\frac14+\frac1{2x}+\frac{\eta}{1-\eta}
            \left(\frac2x+\frac1{1-\eta}\right)<.71^2 .
$$

当 $x\le1.99$，先用脉冲能量 $(M_{u_t})'/2\le-(1-\eta)\mathcal E_0(u_t)$ 与
$|F_t'|\le(4\beta+\sqrt r)\sqrt{\mathcal E_0(u_t)}$，得 $|F_t|\le1$ 且
$$
 (1-F_t)^2\le\frac{(4\beta+\sqrt r)^2}{1-\eta}\frac t2(1-F_t^2)
 \le1.001\, r t(1-F_t^2)/2.
$$
从而 $F_t>0$ 对 $0\le t\le T$ 成立。对 (3) 的 S 作 $[0,T]$ 均匀平均，再用三角权 Cauchy 与 $F_t^2\le F_t$，得
$$
 \frac{|a_T-c_0 f_T|^2}{c_0^2 f_T^2}
 \le \frac T{8 f_T}\le\frac18(2+1.99/(1-\eta))<.71^2.
$$
最后 $.39(1-.71)>.113$。所有负质量窗口的 c 只给存在性，不将其当作实测尺寸上的显式界。无新增物理积分或确认集访问。
