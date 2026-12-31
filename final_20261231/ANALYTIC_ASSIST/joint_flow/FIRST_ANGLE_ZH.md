# 不以时钟归一的真实响应方向，一阶矩下的必要反向费用

使用原零外场、尖球、$0\le\beta=-\tau\le.234$、$a=.18\sqrt3$，仍记 $u=\partial(-L)^{-1}(q-Eq)$、$U=\int u,\ w=u-Ue_0$、$A=P|\nabla X|^2,\ G=\int|\nabla X|^2$，$R_F=EU,\ R_a=E\langle A,u\rangle$。下文 $E\|u\|$ 是先取空间二范数、再取状态一阶矩。没有假设响应或时钟随盒长按幂律增长。

**结论。** 若 $|R_F|\to\infty$ 而 $\limsup R_a/R_F\le0$，则以下三个约束同时成立。
$$
\begin{split}
 &\liminf\frac{4.92\,E[(\operatorname{sgn}(R_F)U)_-]
                  +91\,E\|w\|}{|R_F|}\ge .118,\\
 &\liminf\frac{E\|u\|}{|R_F|}>1.0000008,\\
 &\liminf\frac{E\|w\|}{E|U|}>0 .                               \tag{1}
\end{split}
$$
最后一式只要求 $E|U|\to\infty$，完全无需相消假设。其常数不显式。尤其若 $U$ 几乎不反号，第一式要求 $E\|w\|/|R_F|$ 的下极限至少 $.118/91$。这些门槛很小，优点是即使 $E\|u\|^2/R_F^2$ 指数增长也适用。只有二阶矩看得到的罕见大值不能单独解释抵消。

## 1. 按任意一部分响应幅度选取状态

对任意权 $0\le H\le\|u\|$，以 $\rho=(1+H)/(1+EH)$ 重加权。真稳态 $\chi=O(V)$，由[反射上界](../fixed/REFLECTION_ZH.md)及 $E\|u\|^2=\chi T_q$，
$$
 {\rm Ent}(\rho)\le\log E\rho^2
 \le4.732\beta^2 V+O(\log V)<.26V.
$$
因此[末态熵预算](../fixed/ENTROPY_LOAD_ZH.md)给 $E_\rho G>.118$。下面给出同一预算的反方向显式上界
$$
 E_\rho G<5.03,\qquad E_\rho Q<1640,\qquad
 E_\rho\|A\|^2<8200,\qquad Q=\int X^4.                         \tag{2}
$$

取 $Y=9G/2+Q/72,\ h=\partial Y,\ Z=\int X^2$。由[带限梯度不等式](../fixed_bias/THERMAL_ZH.md) $a\|A\|\le.285\|h\|$。令 $h_1=\langle h,X\rangle=2Y+Q/36$，则
$$
 \|h\|^2\ge \frac{(2Y+Z^2/36)^2}{Z}\ge1.45 Y^{3/2}.
$$
最后一步在 $Z=\sqrt{24Y}$ 取最小。$h_1\le4Y,\ Z\le\sqrt{72Y}$。对充分大盒
$$
 \frac{L e^{.1VY}}{.1V e^{.1VY}}
 \le-.615\cdot1.45 Y^{3/2}+.936Y+22.68+.7\sqrt{72Y}.
$$
右端在 $Y\ge20$ 小于 $-1$，可除以 $Y^{3/2}$ 检查。用凹截断及稳态性得 $E e^{.1VY}\le C e^{2V}$，故 $E_\rho Y\le22.6+o(1)$。一维带宽 1 的 Bernstein 不等式给每个方向的 $\int|\partial_e X|^4\le Q$，按球面平均得到 $\int|\nabla X|^4\le5Q$，从而 (2) 成立。

## 2. 两种不同的一阶角度代价

令 $U'=\operatorname{sgn}(R_F)U$。将上节分别用于 $H=U'_+,U'_-,\|w\|$，得到
$$
 \operatorname{sgn}(R_F) R_a
 \ge .118 |R_F|-(5.03-.118) E U'_--91 E\|w\|-O(1).
$$
这给 (1) 首式。另令 $M=E\|u\|$，$K=M/|R_F|$，在 $M\ge1$ 时直接用 $\nu=(\|u\|/M)\mu$，相同熵预算与 (2) 均成立。令 $v=\operatorname{sgn}(R_F)u/\|u\|$，零点在 $\nu$ 下无质量。则 $E_\nu\|v\|^2=1$、$E_\nu\langle v,e_0\rangle=1/K$。利用 $v-e_0/K$ 作 Cauchy，
$$
 R_a/R_F=K E_\nu\langle A,v\rangle
 \ge .118-\sqrt{8200(K^2-1)}.
$$
故相消时 $\liminf K\ge\sqrt{1+.118^2/8200}>1.0000008$。这里按状态先取空间方向，只用反射上界支付状态选取的熵费。

## 3. 零模式方程单独强制一阶非零模式

对任意足够大的固定 T，有质量、初态和体积一致的 $c_*>0$，使
$$
 \Pr_x\bigg\{\int_0^T(Z(X_s)/6-\beta)ds<.1T\bigg\}
 \le e^{-c_* VT}.
$$
具体地，用[压缩半群](../fixed_bias/ENERGY_ZH.md)第 2 节紧接条件 Gaussian 下尾的估计，先固定一个大 H，使任意初态长度 H 的坏段 $H^{-1}\int Z<6\beta+.7$ 概率不超过 $e^{-c_H V}$。用马尔可夫性对连续 k 段迭代，若全段平均低于 $6\beta+.6$，至少 $.1/(6\beta+.7)> .04$ 比例的段坏，故概率至多 $2^k e^{-.04c_H Vk}$。此处只需取 $T=kH$，也可对一般 T 留出余量后丢掉不足一段的尾部。

沿真实转移记 $D_t=\exp(\int_0^t(\beta-Z(X_s)/6)ds)$。取足够大的固定 $T=kH$ 使 $c_* T>.27$ 且 $e^{-.1T}<1/2$。由[零模式真实方程](../fixed_test/RESPONSE_WARD_ZH.md)的有限时形式，
$$
 U(X_0)=E_{X_0}\left[D_T U(X_T)+
       \int_0^T D_t\big(1-\langle X_t^2,w(X_t)\rangle/6\big)dt\right].
$$
第一项在好段对 $E|U|$ 的贡献至多一半。坏段用 $D_T\le e^{.234T}$、上面的概率界以及 $E U^2\le e^{.26V}$ 作 Cauchy，贡献为 $o(1)$。积分项用 $D_t\le e^{.234T}$、平稳性以及 (2) 在 $H=\|w\|$ 下的结论，故
$$
 E|U|\le\tfrac12 E|U|+o(1)+T e^{.234T}
               [1+\sqrt{1640}(1+E\|w\|)/6].
$$
这给出最后一式。常数依赖长窗估计，未将它解释成实测门槛。没有新增物理积分或确认集访问。
