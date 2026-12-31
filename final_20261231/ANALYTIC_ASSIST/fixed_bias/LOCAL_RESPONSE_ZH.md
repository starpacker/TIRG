# 真灵敏度降到低频必须支付局域四阶代价

沿用 [全阶张量估计](TENSOR_ZH.md) 的原 M1、零场和质量窗，$V=R^3,D=1/V,\ell=1+\log V$。以下 u 可以是时间向量 $(\partial P_tq)_{t\ge0}$ 或静态向量 $\partial(-L)^{-1}(q-Eq)$，$q$ 为原零模，$\mathcal N^2=E\|u\|^2$。令
$$
 d^2=\frac{E\|\nabla u\|^2}{\mathcal N^2},\qquad
 Q_u=\frac{E\int X^4 |u|^2}{\mathcal N^2}.
$$
空间用归一化平均，时间向量的绝对值含 $L^2(dt)$。两类各自归一化，不作同一性假设。

**定理。** 对所有充分大的 R 有体积和质量一致的 $c>0$，
$$
 \boxed{\qquad d\sqrt{1+Q_u}\ \ge\ c\ell^{-3}.\qquad}             \tag{1}
$$
特别，若 $d=O(R^{-\alpha})$，$\alpha>0$，则 $Q_u\ge c' R^{2\alpha}\ell^{-6}$。若 $Q_u=R^{o(1)}$，任何固定正幂的降频都不成立。这里 $Q_u$ 含**相同位置**的场与真实响应，不能用全局 $E[(\int X^4)\|u\|^2]$ 替代。结论补充 [双频带定理](TWO_BAND_WARD_ZH.md) 和 [电流记忆定理](CURRENT_MEMORY_ZH.md)，无新增积分或确认集访问。

## 1. 把双壳证明中的点值上界换成局域响应成本

记 $A=\sqrt{1+Q_u}$，反设 $\ell^3 d A\to0$。由上述双频带和电流记忆定理，动态及静态均有
$d\ge c R^{-13/24}\ell^{-3}$，因而 $AV^{-1/2}\to0$。第 3 节的独立矩估计以 $p=2$ 即得每盒 $Q_u$ 有限。

沿用双频带证明的 $h,s,x,X_s,U_s,m_s,z_s,\Pi,M_s$。动态仍在 $[2h,T]$ 时间 Hilbert 空间取 $U_s(t)=\partial P_{t-s}q(X_s)/\mathcal N$。静态取 $U_s=u(X_s)/\mathcal N$，沿实际转移多常量漂移 $-e_0/\mathcal N$，其投影 $\Pi e_0=0$。固定盒的静态微分可直接用张量定理的光滑版本以及 $Lu=-Db^*u-e_0$。以下只有有限时间的 Itô 等式。具体可按固定盒先截断场坐标再去截断，因平方和探针配对所需的 $U_s,\partial U_s$ 二范数均有限，新增的 $Db^*U_s$ 二范数由下式控制。带 Brownian 探针的乘积等式也可对两个平方可积鞅先作协方差恒等式，再沿时间分部，无需预设 $U_s$ 四阶矩。

由归一化和张量估计，
$$
 E\|X_s^2U_s\|^2\le Q_u,\qquad
 E\|U_s\nabla X_s\|^2\le C,\qquad
 E\|Db^* U_s\|^2\le C A^2.                                  \tag{2}
$$
最后一步仅用 $P$ 收缩及 $P\operatorname{div}$ 在二范数上的算子范数至多 1。因此 $E\|m'_s\|^2\le C A^2$，包括静态低模源。$M_s$ 的平方 Itô 等式直接给
$$
 D\int_h^{2h} E\|\partial M_s\|^2ds\le C d^2+C h A d=o_R(1).
$$
这已经替代双频带证明的第 2 节。

在该文第 3 节的空间与时间振荡估计里，代入新的 $m'_s$ 界，得
$E\int B(y)^2dy\le C\ell^3(d^2+hAd)=o_R(1)$。核远尾只用粗界 $\|z_s\|_\infty^2\le C_h V$ 及 $O(V^{-4})$ 尾质量，不需要 A 代替真实全场上确界。静态 $F_s$ 在局部再加常数，用以支付低模源。因此双频带证明的条件重叠 (6) 和真实时滞配对 (8) 仍成立。后者中含 $n'_s$ 的项至多 $CAd$。

## 2. 真实高带协方差的两处改动

本节完全采用双频带证明第 4、5 节的记号，$H_s=H_{p,s}$ 是当前内部壳的 Brownian 探针，$n=\Lambda m$，$m=E_xU,z=E_x X,\xi=X-z$。$\mathcal I$ 对初态、转移、位置和时间取平均。先注意
$$
 \mathcal I z^4|m|^2\le C(1+Q_u).                            \tag{3}
$$
在各个 x、位置、s 下将 $m=E_x U$ 拆成 $|X|\ge |z|/2$ 和补集。第一块用 Cauchy 后 $z^4$ 可换成 $16X^4$，第二块用 $z^4\Pr_x(|\xi|>|z|/2)\le C h^2$ 乘 $E_x|U|^2$。对全部变量平均即得。

三次势中 $n$ 换成 m 的误差至多
$$
 (\mathcal I H_s^2|n-m|^2)^{1/2}(\mathcal I X^4|U|^2)^{1/2}
 \le C d A .
$$
由双频带证明的 Bessel 估计 (9) 及 (3)，含确定项 $z^2$ 的配对至多 $C A(d+V^{-1/2})=o_R(1)$。其余 $2z\xi$ 和 $\xi^2$ 项仍按原文使用短时中心矩。故该文式 (10) 保持成立。

主动项先只分部一次，
$$
 2a\mathcal I\left[\nabla H_s\cdot\nabla X\langle n,U\rangle
           + H_s\,\nabla X\cdot\langle\nabla n,U\rangle\right].
$$
含 $\nabla n$ 项以及第一项中 $n$ 换 m 的代价至多 $C d$，因为 $\mathcal I|U\nabla X|^2\le C$。对 $U-m$ 的确定场部分，用
$\mathcal I|m\nabla z|^2\le C$ 以及对 $\nabla H_s$ 的同一 Bessel 估计，代价至多 $C(d+V^{-1/2})$。这里 $m\nabla z$ 的界来自条件 Cauchy 和 $U\nabla X$，探针导数只改变有界 Fourier 系数。中心涨落部分用 $\mathcal I|U-m|^2\le Ch$、$E_x|\nabla H_s|^2|\nabla\xi|^2\le Ch$，代价 $Ch$。最后只对保留项分部，
$$
 \mathcal I |m|^2\nabla H_s\cdot\nabla X
 =\mathcal I |m|^2 H_{Kp,s} X
  -2\mathcal I X\,\nabla H_s\cdot\langle m,\nabla m\rangle .
$$
末项因 $E_x\nabla H_s=0$ 可把 X 换成 $\xi$，至多 $C\sqrt h\,d$。因此无需估计 $X\nabla U$ 的四阶加权矩，双频带证明式 (11) 仍成立。保留的两个壳的波数平方平均相差至少 .16，按该文式 (12) 相减后矛盾。证毕。

## 3. 约束局域高场尾部

更一般地，令 $Q_{u,p}= E\int |X|^p|u|^2/\mathcal N^2$。若某个 $p\in[2,4]$ 有 $Q_{u,p}=O(1)$，则
$$
 d\ge c_p R^{-(13/48)(4-p)}\ell^{-3}.                         \tag{4}
$$
为此对任意时刻先从完整初态运行固定时间 1，用 $z=E_x X_1$ 和 $\xi=X_1-z$。由 [局部内缩](../fixed_local/DILATION_ZH.md) 有 $\|z\|_\infty\le C R^{13/24}$。对 $W=u(X_1)$，条件转移的逐点次高斯界与熵不等式给
$$
 E_x \xi^2 |W|^2\le C E_x[ |W|^2 + D|\partial W|^2 ] .
$$
再分别将 W 换成 $\xi W$ 和 $\partial W$，利用 $D|\partial\xi|^2=N/V\le5$，得到
$$
 E_x \xi^4 |W|^2\le C E_x[
 |W|^2+D|\partial W|^2+D^2|\partial^2 W|^2 ].
$$
按张量定理 $j=0,1,2$，平均后至多 $C\mathcal N^2$。逐点用
$|X|^4\le C[|\xi|^4+\|z\|_\infty^{4-p}|X|^p]$
（按 $|X|>2\|z\|_\infty$ 分开），故 $Q_u\le C(1+R^{(13/24)(4-p)}Q_{u,p})$。代入 (1) 得 (4)。$p=2$ 的矩界已由张量定理无条件支付，恢复旧的幂次。若 $p>2$，则有严格加强。

该证明未假设任何无条件的 $p>2$ 局域矩界。即使普通稳态的 $E\int X^4$ 一致有界，也不能拿它代替 $Q_u$。同目录 `check_local_response.py` 复核指数和频带算术。
