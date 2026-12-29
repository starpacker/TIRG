# 从零模反馈到真正的首壳时钟

**若原三维 M1 的首壳弛豫真的变慢，在已证恢复力下端的质量窗里，非线性力必须在整个弛豫时间上持续返回同相分量。只靠等时的零模反馈抵消不足以建立这一结论。**

## 1　同时适用于零模与首壳的恒等式

沿用 power 的 $s,\psi,V,D,\tau,a$。设 $\phi=\psi-m$，$m=E\int\psi$，$\sigma^2=E\int\phi^2$，$\Lambda=\tau+(m^2+\sigma^2)/6$。$X_k=\widehat\phi_k$，$s_k=E|X_k|^2$，$\chi_k=Vs_k$。对 $k=0$ 或任一首壳模定义
$$
 F_k=\left[a\,\delta|D\phi|^2-\frac m6\delta\phi^2
       -\frac{\delta\phi^3-3\sigma^2\phi}{18}\right]^\wedge_k,\qquad
 \lambda_k=\Lambda+9|k|^2/R^2 ,
$$
其中 $\delta$ 为减去同臂稳态期望。此处的三次项只是按实际方差作精确加减，不假设 Wick 分解。展开原扩散给
$$
 dX_k=(-\lambda_k X_k+F_k)ds+\sqrt{2/V}\,dB_k ,
 \qquad E|dB_k|^2=ds .
$$
令 $\rho_k(t)=\operatorname{Re} E[\bar X_k(0) X_k(t)]/s_k$，
$B_k(t)=\operatorname{Re} E[\bar X_k(0)F_k(t)]/s_k$。下文的 $B_k(t)$ 指响应，噪声只出现在上式。由适应性和稳态方差方程，
$$
 B_k(0)=\lambda_k-\chi_k^{-1},\qquad
 B_k(t)=\rho_k'(t)+\lambda_k \rho_k(t)\quad(t>0).
 \tag{1}
$$
梯度项和二次项只含三点累积量，三次项只含四点累积量。后一性质对不同时间也成立，因为三种可能的内部配对合计 $3\sigma^2 E[\bar X_k(0)X_k(t)]$。因此对原真实非高斯分布，(1) 直接给有符号的三、四点组合。

设 $T$ 是连续首壳自相关首次下降到 $e^{-1}$ 的时刻，$\lambda_e>0$。则
$$
 \frac1T\int_0^T B_e(t)dt
 \ge \lambda_e/e-(1-e^{-1})/T . \tag{2}
$$
由 r4/prior/xi/FEEDBACK_ZH.md，若 $-.25\le\tau\le0$，$\liminf\Lambda>.050$。故 $T\to\infty$ 必须有上式左侧下极限大于 $.050/e>.01839$。这条必要条件不要求零模谱集中、归一峰度有界或 $\chi_e$ 发散。温度或质量窗外不可移植该常数，离散时间插值也不自动满足连续首次穿越条件。

## 2　有多少必须由较大波数提供

对 $1\le K<R$，令 $u=P_{\le K}\phi$，$M_j=(E\int |u|^j)^{1/j}$。定义 $F_k^{\rm low}$ 用 $u$ 和 $M_2^2$ 代替 $\phi,\sigma^2$，保留相同 $m$。记 $F_k^{\rm out}=F_k-F_k^{\rm low}$。定义对应的 $B^{\rm low},B^{\rm out}$。在每个时间，包括很长时差，由 Cauchy 得
$$
 |B_k^{\rm low}(t)|\le
 \frac{(a(K/R)^2+|m|/6)M_4^2+(M_6^3+3M_2^3)/18}{\sqrt{s_k}}
 =:\epsilon_{k,K}. \tag{3}
$$
具体地，单 Fourier 系数不超过空间绝对值平均，$\int|Du|^2\le(K/R)^2\int u^2$，各项减均值仅减小二范。立方按 $E(\int |u|^3)^2\le M_6^6$，配对项用 $\|X_k\|_2\le M_2$。

所以 (2) 的右端减去 $\epsilon_{e,K}$ 就是外部贡献的下界。在累积量和中，外部二次顶点必含一条 $>K$ 和另一条 $>K-1$ 的腿。三次顶点至少还有第二条 $>(K-1)/2$ 的腿。这由动量守恒直接得出，配对减项按各自内部腿对应划分。不能由此认定它们都在最外面一层锐截断壳。

例如仅在候选标度满足 $s_k\gtrsim R^{-2\Delta}$、$M_6\lesssim(K/R)^\Delta$、$\Delta>0$ 时，令 $K=\lfloor R^\beta\rfloor$。二次均值项在 $\beta<1/2$ 时消失，三次项在 $\beta<2/3$ 时消失，梯度项在 $\beta<(2+\Delta)/(2+2\Delta)$ 时消失。因而任意 $0<\beta<1/2$ 时，(2) 的必要回返全部来自外部。此例为条件推论，没有将平衡 Ising 指数或谱包络套入 M1。

## 3　独立的静态与动态检查

写 $\gamma=\chi_0/\chi_e-1=(2\pi\xi/L)^2$。由 (1) 精确得到
$$
 \gamma=\chi_0[9/R^2+B_0(0)-B_e(0)] .
$$
若 $\gamma$ 有界且 $\chi_0/R\to\infty$，则 $R[B_0(0)-B_e(0)]\to0$。这要求两项的总差没有未消掉的 $1/R$ 项，不能据此删去其中任一顶点的锐边界贡献。更一般地，若能在整个候选族上证明 $B_e(0)\le\lambda_e-c$，$c>0$，则 $\chi_e\le1/c$。在匹配的 $\xi/L$ 有界列，$\chi_0$ 也有界。若能证明 (2) 左侧在长时间的上极限低于 $.050/e$，则排除该窗内的首壳首次穿越时间发散。这两个排除判据各有独立含义。

还有一条无须计算时间导数的等式。令 $Y=\int_0^T e^{-\lambda_e(T-t)}F_e(t)dt$，$a_T=e^{-\lambda_e T}$。其沿首帧投影的系数正好等于 $\rho_e(T)-a_T$。在实内积 $\operatorname{Re}E[\bar X Y]$ 下把温和解投到首帧正交补，得
$$
 \frac{E|Y|^2}{s_e}\ge
 (\rho_e(T)-a_T)^2+
 \left(\sqrt{1-\rho_e(T)^2}-
 \sqrt{\frac{1-a_T^2}{\lambda_e\chi_e}}\right)^2.
$$
这是反三角不等式。噪声卷积与首帧正交，但与 $Y$ 一般相关。若 $T,\chi_e\to\infty$ 且恢复力有正下端，则 $Y-X_e(T)$ 的二范为 $o(\sqrt{s_e})$。对首壳作此推导没有将零模时钟当作首壳时钟。

## 4　与单源结论合用

在 power/AUDIT_DEEP_ZH.md 的更窄质量窗，$1+V\mathcal P(H_m)\asymp\chi_0$，这里 $H_m$ 只含非零模与总体均值。在匹配列上 $\chi_e\asymp\chi_0$。若还要求首壳时钟发散，就必须同时有单源谱的增长（若要求磁化率发散）和式 (2) 的有号回返。尚缺实际族的源谱和首壳上界。本文的 $F_0$ 含零模，不能直接代替 $H_m$。
