# 全负质量窗的无条件 Stein 载荷常数

原 M1、零场、真实稳态 $\mu$，$0\le\beta=-\tau\le.234$。记 $n=N/V$，N 为实自由度数，$Z=\int X^2$，$G=\int|\nabla X|^2$，$\kappa=k(q)/{\rm Var}(q)$ 为[归一化 Stein 核](../fixed_bias/CLOCK_OR_LOAD_ZH.md)。充分大盒无需时钟标度假设就有
$$
 E[G\kappa]>.118,\qquad E[\Lambda\kappa]>2.055.
$$
第二项用[正交分解](../fixed_bias/ORTHOGONAL_WARD_ZH.md)的 $\Lambda\ge17.4168 G$，两个分解不可叠加。若绝对时钟次指数，可用更强的 .3459、6.02447112。

## 熵预算

由[反射上界](REFLECTION_ZH.md)、$E\kappa^2=T_m/\chi$ 和 $\chi\ge c>0$，
$$
 H(\kappa\mu\mid\mu)\le\log E\kappa^2\le4.732\,\beta^2 V+O(\log V)<.26V.
$$
对预算内任意光滑、有正下界、紧集外常数的概率密度 g，以 $g(X_1)$ 加权真实稳态路径。时刻 t 的分布 $\rho_t\,dx=(P_{1-t}g)\mu$ 对 $\mu$ 的相对熵至多 $.26V$。密度鞅给新漂移 $b+\sqrt{2D}\theta$，其中 $\theta=\sqrt{2D}\partial\log P_{1-t}g$，$D=1/V$。写 $\lambda_t=E_{\rho_t}\|\theta\|^2$，则 $\int_0^1\lambda_t dt\le .52V$，由鞅的熵恒等式扣去初态熵即得。

充分大盒 $4.18<n<4.19$，$\operatorname{tr}K/N<.601$。由[径向比较](../fixed_bias/THERMAL_ZH.md)式 (4) 前的逐场估计，
$$
 L e^{.1VZ}/(.2V e^{.1VZ})\le4.19+.434Z-Z^2/18 .
$$
右端在 $Z\ge14$ 小于 $-.6$，全局小于 6。凹截断及稳态性给 $E_\mu e^{.1VZ}\le11e^{1.4V}$。熵不等式给各时刻 $E_{\rho_t}Z\le16.61$。真实漂移散度为 $-9\,\operatorname{tr}K+\beta N-NZ/6$，主动项因实正交基平方和恒定而无迹。故 $E_{\rho_t}\operatorname{div} b\ge-8.2N$。

## 微分熵与梯度

记 $h=-\int\rho\log\rho$、$I=\int|\partial\log\rho|^2\rho$、$Y=N e^{2h/N}/(2\pi e)$。由 Fokker–Planck 分部和 Young，
$$
 h'\ge-8.2N+D I-\sqrt{2D I\lambda_t}
      \ge-8.2N+.7D I-\lambda_t/.6 .
$$
固定盒稳态各方向 Fisher 有限，由[终端平移](../fixed_bias/STEIN_TAIL_ZH.md)对各固定基向量使用同样的线性时间权即得，漂移导数为多项式。$P_{1-t}g$ 有上下界和有界梯度，故时变 Fisher 有界。分部可先截断熵导数和空间半径，依次去掉空间截断、熵截断，漂移平方矩及 Fisher 控制通量，有限二矩及 Fisher 保证熵有限。

有 $IY\ge N^2$。用方差 a 的高斯对数 Sobolev 不等式作用于相对高斯密度，展开两边消去二阶矩后得 $-h+(N/2)\log(2\pi a)\le a I/2-N$，取 $a=N/I$。因此 $Y'\ge1.4n-(16.4+\lambda_t/(.3N))Y$，舍去初态非负项后，
$$
 Y(1)\ge\frac{.7\cdot4.18}{8.2}(1-e^{-16.4})e^{-.52/(.3\cdot4.18)} .
$$
对 $A=K+\epsilon I_N$，高斯最大熵作用于 $A^{1/2}X$ 给 $E_g(G+\epsilon Z)\ge(\det A)^{1/N}Y(1)$。固定 $\epsilon=10^{-6}$，行列式几何平均的对数趋于 $3\int_0^1 r^2\log(r^2+\epsilon)dr\ge-2/3$。几何平均最终大于 .51。两个指数因子分别大于 .999、.65，故 $E_g G>.51(.7)(4.18)(.999)(.65)/8.2-.00001661>.118$。一般密度先截断再光滑逼近，在每个固定盒同时保持熵收敛和带权 $L^1((1+Z)\mu)$ 收敛，因 $G\le Z$ 结论适用。对 $\kappa$ 有严格熵余量。

允许边缘密度有指数低谷。未约束条件电流与高模修正的合并符号，Gate D 仍开放。

