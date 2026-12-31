# 静态消磁若成立，主动脉冲必须先产生正响应再出现足量负响应

在原 M1、原尖球、固定驱动和零外场，考虑 $\chi\to\infty$。若真实指数半值时间不超过 $2\chi$ 的量级（下文精确写为比值上极限不超过 2），该窗口的隐电流无正的首阶贡献，而**无折扣静态主动响应** $R_a/\chi$ 的上极限非正，则真实脉冲必须出现分开的正、负响应。下面量化两者的面积、时间和负部一阶矩。没有将有限折扣结论直接当成静态结论。

## 1　全质量窗无折扣的主动能量上界

沿用[复频圆盘](../joint_flow/DISK_ZH.md)的 $u_t=\partial P_t q,\ F_t=E\int u_t,\ A_t=E\int|\nabla X|^2u_t,\ N_t^2=E\|u_t\|^2,\ M_t=E\langle u_t,(I-K/4)u_t\rangle$。有某个全时间通用的 $.39<c_0<.5$，使任意 $T\ge0$ 有
$$
 \int_0^T |A_t-c_0 F_t|^2dt
 \le \tfrac1{16}\int_0^T F_t^2dt
    +.12\int_0^T(N_t^2-F_t^2)dt,
 \qquad
 \boxed{\quad \int_0^T A_t^2dt\le \tfrac9{16}\int_0^T N_t^2dt .\quad} \tag{1}
$$
证明从该文式 (6) 的时域版本出发，在不乘折扣的情形保留 $\beta(M_t-F_t^2)$。初值 $M_0-F_0^2=0$，末值非负。令 $\mathcal J,C,f,z,\ell$ 如该文第 3 节，有
$$
 \int_0^T|A_t-c_0F_t|^2dt
 \le \mathcal J C f^2z\int_0^T F_t^2dt
       +\mathcal J\beta\int_0^T(M_t-F_t^2)dt.
$$
由 $\mathcal J+\ell^2 C f^2 z<\ell c_0$ 得 $\mathcal J C f^2z\le c_0^2/4\le1/16$，且 $\mathcal J\beta<1.02\cdot .5\cdot .234<.12$。这是 (1) 的第一式。令 $x^2=\int F^2/\int N^2$ 在同一窗中取值，$0\le x\le1$。用三角不等式和
$x/2+\sqrt{.12-.0575x^2}\le3/4$ 得第二式。根式不等式移项平方后差在 $[0,1]$ 递减，末点为零。特别有
$$
 \int_0^\infty A_t^2dt\le9\chi/32.                               \tag{2}
$$
这里无需预设 $T_q$ 或 $R_F$ 的大小和符号。

## 2　什么时候必有显著的正阶跃

取 $T_E$ 为[指数半值时间](FORECAST_ZH.md)，$\lambda_*=1/T_E$。用 $s^2={\rm Var}(q)$，$J_{\lambda_*}$ 为该窗口的真实条件电流记忆。以下只加两个条件
$$
 \limsup T_E/\chi\le2,\qquad
 \limsup E J_{\lambda_*}/s^2\le0 .                              \tag{3}
$$
它们不涉及无折扣静态响应。记 $A(\lambda)=\int_0^\infty e^{-\lambda t}A_tdt$，$F(\lambda)$ 同理。真实通量式与未来预测误差界给
$$
 y=F(\lambda_*)/\chi=\tfrac12-EJ_{\lambda_*}/s^2,\qquad
 y^2\le N_{\lambda_*}^2/\chi^2\le T_E/(4\chi).
$$
故 (3) 同时要求 $\liminf T_E/\chi\ge1$。以[两次得分平移](../joint_flow/CENTERED_ZH.md)的 $c=.0105+\omega B_*$ 及[预测证明](FORECAST_ZH.md)式 (6)，额外端点非负，故
$$
 \liminf A(\lambda_*)/\chi\ \ge\
 \liminf\left(c y-\frac{\omega T_E}{4\chi y}+\frac h\chi\right)
 \ge \frac{.0105+\omega(B_*-2)}2 .
$$
这里固定取以下两质量点的相应上端点行。数值均保守向下舍入。

| $\beta$ | $A(\lambda_*)/\chi$ 下极限严格大于 $L$ | 正阶跃高度 $P$ | 前后有号面积 $M$ |
|---|---:|---:|---:|
| .234 | .067 | .063 | .040 |
| .15625 | .092 | .088 | .065 |

亦可按[真实谱形状](SPECTRAL_ZH.md)将本段第一式中 $T_E/(4\chi)$ 换成 $(T_E/(4\chi))\exp(-\mathcal I_E)$。第 3 节的时间宽度仍需 (3) 对 $T_E/\chi$ 本身的上界。

## 3　从正阶跃到静态的必要反向响应

定义归一化脉冲和阶跃
$$
 a(r)=T_E A_{rT_E}/\chi,\qquad Z(s)=\int_0^s a(r)dr .
$$
本节 a 是时间函数，与固定驱动常数分开。由 (2)–(3)，$\|a\|_{L^2(\mathbb R_+)}\le .75+o(1)$。分部至 5 并保留尾部，
$$
 A(\lambda_*)/\chi
 =\int_0^5 e^{-r} Z(r)dr+e^{-5}Z(5)+\int_5^\infty e^{-r} a(r)dr
 \le\max_{[0,5]} Z+\tfrac{e^{-5}}{\sqrt2}\|a\|_2 .
$$
尾部小于 .0036。因此不论静态响应如何，充分大盒都存在 $s_*\in[0,5]$ 使 $Z(s_*)>P$。由 $|Z(r)-Z(s)|\le(.75+o(1))\sqrt{|r-s|}$，$s_*>.0009$ 且
$$
 Z(s_*-.0009)>M,\qquad Z(s_*+.0009)>M,
$$
两式有固定正余量。

现在额外假设 $\limsup R_a/\chi\le0$，其中 $R_a=\int_0^\infty A_tdt$ 在每个固定盒先取无折扣极限。令 $t_\pm=(s_*\pm.0009)T_E$，则
$$
 \boxed{\quad
 \int_0^{t_-} A_tdt>M\chi,\qquad
 \int_{t_+}^\infty A_tdt<-M\chi,\qquad
 t_+-t_-=.0018\,T_E .
 \quad}                                                        \tag{4}
$$
所以仅在前段和后段各自计入正部和负部，面积都至少为 $M\chi$。由 (2)，这两个时间集合各自的 Lebesgue 长度均至少为 $32 M^2\chi/9$。此外
$$
 \frac1\chi\int_0^\infty(1-e^{-t/T_E})(A_t)_-dt
 \ge \frac{A(\lambda_*)-R_a}{\chi},
 \qquad
 \liminf\frac1{\chi T_E}\int_0^\infty t(A_t)_-dt>L .             \tag{5}
$$
其中 $(x)_-=\max(0,-x)$，末式只用 $1-e^{-r}\le r$。因而若 (3) 成立且该负部矩的上极限小于等于 $L$，则 $\liminf R_a/\chi>0$。结论不依赖冲量响应是否恰好变号一次。

[check_overshoot.py](check_overshoot.py) 在相邻 joint_flow 的两个已验证参数表上检查新增的有理阈值与尾部常数。未证 (3) 对实际候选成立，亦未排除这种大面积反向响应。没有新增物理积分或访问确认集。
