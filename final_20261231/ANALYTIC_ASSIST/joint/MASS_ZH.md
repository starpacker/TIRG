# 同时约束主动与质量响应，保留径向涨落的正代价

在[联合有号定理](SIGN_ZH.md)的原 M1、符号与参数表下，写 $m=Eq$，$R_\tau=-E\int Xu$ 是裸质量 $\tau$ 的微扰响应，$c,B_*,t,C,\ell,\omega,h$ 沿用原表。定义
$$
 U_1(X)=\int X u,\qquad Z_1=E[(U_1-tR_F q)^2].
$$
对全质量窗各行的全部充分大盒，**不带比值前提**有
$$
 \boxed{\quad
 R_aR_F\ge(c+\omega B_*) R_F^2-\omega\chi T_q+hR_F+
             \frac{\ell C}{2}Z_1,\qquad
 Z_1\ge(R_\tau+t m R_F)^2 .\quad}                                  \tag{1}
$$
同一式对每个实数 $\sigma$ 同时给出
$$
 (R_a+\sigma R_\tau)R_F
 \ge \left(c+\omega B_*-t m\sigma-\sigma^2/(2\ell C)\right)R_F^2
      -\omega\chi T_q+hR_F+
      \frac{\ell C}{2}E[(U_1-tR_F q-\sigma R_F/(\ell C))^2].           \tag{2}
$$
这里 $\sigma$ 可取独立校准的质量曲线斜率，不将未知临界质量中心设为常数。

**证明。** 在前篇 (3) 的推导中，唯一以 $X(v-t)$ 测试的向量为 $K(X-U)$，其空间平均在每个状态下恰为零。逐状态先去掉测试的空间常数，再用
$$
 E\langle K(X-U),X(v-t)\rangle
 \ge-\frac{e}{2\ell C}
       -\frac{\ell C}{2}\big(E\|X(v-t)\|^2-E(\int X(v-t))^2\big).
$$
乘回 $R_F^2$ 得 (1)，再配方得 (2)。

若 $R_F=0$，对 u 本身用前篇 (2) 的未归一式，$C E\|Xu\|^2\le\beta\chi T_q$，从而 $\ell C Z_1/2\le\ell\beta\chi T_q/2\le\omega\chi T_q$。因此除法没有丢掉退化情形。$Z_1$ 在固定盒有限，由相同能量式和稳态矩界得到。

### 对未知混合方向的限制

若 $|R_F|\to\infty$ 且 $\limsup\chi T_q/R_F^2\le B_*$，由 (2) 及 $|m|\le\sqrt z<4$，在整个质量窗中对 $|\sigma|\le .001$ 有
$$
 \liminf \frac{R_a+\sigma R_\tau}{R_F}\ge
 .005-4(.64)(.001)-\frac{.001^2}{2\ell C}>.0024 .
$$
用首行参数。$z<16$ 只需真实径向平均不等式 $z^2/18\le4.19+.234z$。若斜率为负，由[严格正场](../fixed_bias/BIAS_ZH.md)可把线性损失直接去掉，首行在 $-.03\le\sigma\le0$ 时仍有严格正余量。若 $\beta=.15625$，$m>.47$，用第三行，在 $-.08\le\sigma\le0$ 下由端点与凹性仍有正余量。未证明真实临界斜率在这些区间之内。

