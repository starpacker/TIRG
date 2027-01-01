# 零模专用的条件 Fisher 改进

沿用 [FISHER_ZH.md](FISHER_ZH.md) 的原稳态和记号，仅取 $x=q$ 为零模。
记 $P_*=V\operatorname{Var}(E[q\mid Y])$。
有
$$
 D F_c+\left|\Delta_B-V E\|(Hb)^\circ\|^2\right|
 \le C\left(1+V^{1/4}\sqrt{\min(P_*,H_B)}+\sqrt{H_B}\right).
$$
此处改进来自分别处理一次和二次系数，尤其在预测份额小的时候有效。

因为 $H1=0$，主动项不见常量，
$$
 H b(X)= H b(Y)-q H Y^2/6-q^2Y/6 .
$$
记 $Z_\eta=\operatorname{div}_Y\eta+\eta\cdot Hs$。
当 $\eta=H Y^2$ 时，[一般估计](FISHER_ZH.md)给
$E|Z_\eta|^2\le C V^{3/2}$。
由完整密度对 $Y$ 分部有 $E[(q-Eq)Z_\eta]=0$，故
$E[q^\circ Z_\eta]=-E[(E[q\mid Y]-Eq)Z_\eta]$。
两种形式分别用 Cauchy 就得到带最小值的项。
当 $\eta=Y$ 时，下面直接证明 $E|Z_Y|^2\le CV$。
又 $E|(q^2)^\circ|^2\le C H_B/V+C e^{-cV}$，所以二次项代价至多
$C\sqrt{H_B}+Ce^{-c'V}$。代入条件 Fisher 恒等式即得结论。

为证明 $Y$ 方向估计，取单位稳态区间、相同的 $J_t$ 和 Malliavin 记号。
写 $N_t=\sqrt{2D}H(W_1-W_t)$，取绝对连续的受控变分
$$
 w_t=t(Y_t+N_t),\quad w_0=0,\ w_1=Y_1,\qquad
 p_t=\frac{Y_t+N_t+tH b(X_t)-tJ_t(Y_t+N_t)}{\sqrt{2D}} .
$$
布朗增量恰好抵消，$\dot w_t=J_t w_t+\sqrt{2D}p_t$。
由于 $J_tX_t=(-9K+\beta)X_t-PX_t^3/6+2aP|\nabla X_t|^2$，
其二矩由 $E\|b\|^2\le C$ 与四矩控制。$J_t q_t$ 同样有界。
而 $N_t$ 独立于 $X_t$，协方差至多 $2D I$，故
$E\|J_tN_t\|^2\le 2D E\|J_t\|_{\rm HS}^2\le C$。
于是 $E\int\|p_t\|^2dt\le CV$。

$\mathfrak D_s X_t$、$\mathfrak D_s N_t$ 的算子范数至多 $C\sqrt D$。
对 $p_t$ 求导后，对每个 $s,t$ 取 Hilbert–Schmidt 二矩，
恒等算子和 $J_t$ 项至多为 $CV$。剩余项由
$$
 E\|D^2b(X_t)[\cdot,Y_t+N_t]\|_{\rm HS}^2
 \le CV E\left[\|X_t(Y_t+N_t)\|^2+\|\nabla(Y_t+N_t)\|^2\right]\le CV
$$
控制，最后用四矩及独立性。综上
$E\iint\|\mathfrak D_s p_t\|_{\rm HS}^2dsdt\le CV$。
预见散度二矩和终点条件投影与一般估计相同，得到 $E|Z_Y|^2\le CV$。
