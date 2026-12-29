# 条件 Poisson 校正的显式试探和有号余项

同 [恢复力文](recovery.md) 的原稳态，$L=b\cdot\nabla+V^{-1}\Delta$，$U_q=\tau q+\int\psi^3/18$，$b_0=-U_q+a_g G$，$G=\int|D\psi|^2$。本篇接入 [热项与主动项分解](../../TIRG_Phase03_BOUNTIES_20261229/integration/B06_THERMAL_ACTIVE_FEEDBACK.md) 和 [真实投影方程](../../TIRG_Phase03_BOUNTIES_20261229/integration/B06_PROJECTED_Q_SCORE.md)。令 $\Pi_q$ 为给定 $q$ 的条件期望，$Q=I-\Pi_q$。这两个投影不同于 Fourier 截断。

## 1　把主动得分与热项一起校正

取任何实光滑多项式试探 $u$。记 $r=b_0-Lu$，$e=Qr$，$h=f_q-f_m$。真实全场得分分部积分和 $E L(\partial_q u)=0$ 给
$$
 E[f_q Lu]=E[\partial_q Lu]
 =E[(\partial_q b)\cdot\nabla u]=-E[\nabla U_q\cdot\nabla u].
$$
用到了主动场在均匀平移下不变。故有两条精确式，
$$
 \begin{aligned}
 \Lambda &= E[\nabla U_q\cdot\nabla u]-E[r f_q],\\
 \Lambda-I_m/V &= E[\nabla U_q\cdot\nabla u]+E[f_m Lu]-E[e h].       \tag{1}
 \end{aligned}
$$
当 $Qu=u$，$e=QF-QLQ u$ 是协作者要求的真实条件残差。公式也允许 $u$ 未中心化，只要保留实际 $Lu$，不能将它擅自换成 $LQu$。$QF=Qb_0$，与 [条件得分文](recovery.md) 一致。这里把热项和相对得分的同一残差先相加，恰好留下 $h/V$ 乘 $V$，不用分别估计两项很大的逆算子。$E[f_m Lu]$ 仍须用真实边缘付费。

记 $C_u=E[\nabla U_q\cdot\nabla u]$，$c=I_q/V,\ i=I_m/V$。于是
$$
 \begin{aligned}
 |\Lambda-C_u|&\le\sqrt{c\,V E r^2},\\
 |\Lambda-i-C_u-E[f_m Lu]|&\le \sqrt{(c-i)\, V E\operatorname{Var}(r\mid q)}.
 \end{aligned}                                                       \tag{2}
$$
第二式可用任意 $q$ 函数近似 $r$ 给条件方差上界。若有 $V E(\Pi_q Lu)^2=O(1)$ 和 $i=o(1)$，边缘项为 $o(1)$。没有这两个条件时，第一式仍成立。对多个试探不必分别加绝对值。对 $Y=(b_0,Lu_1,\ldots,Lu_k)$ 和 $v=(\Lambda,C_{u_1},\ldots,C_{u_k})$ 有 $c V E[YY^\top]\succeq vv^\top$，可对矩阵的同一有号组合检验。$u=q$ 只给恒等式，不能用来断言条件校正消失。

## 2　原模型中精确消去显式的梯度平方

取 $A=\int\eta^2,\ \eta=\psi-q$，$N=\#B_R$。首先取 $u=-a_g A/18$。因 $\eta$ 在原球内，和漂移配对时投影精确去掉，
$$
 \begin{aligned}
 LA&=-18G-2\tau A-\tfrac19\int\eta\psi^3
           +2a_g\int\eta|D\psi|^2+2(N-1)/V,\\
 r_A&=-U_q+\frac{a_g}{18}
     \left[-2\tau A-\tfrac19\int\eta\psi^3+
                 2a_g\int\eta|D\psi|^2+2(N-1)/V\right],\\
 C_u&=-\frac{a_g}{54}E\int\eta\psi^2 .
 \end{aligned}
$$
$r_A$ 中不再有单独的 $a_g G$，含场乘子的主动三次项仍在，符号已固定。若严格采用 $Qu=u$，改用 $u_0=-a_g(A-\Pi_q A)/18$。这时
$$
 Q(b_0-Lu_0)=Q r_A-\frac{a_g}{18}(\Pi_q A)'(q)\,QF .
$$
这是因 $QLf(q)=f'(q)QF$。该式只在给定条件均值有相应导数时使用，也可先取光滑的一元试探。不能同时删除此导数又认定 $Qu=u$。

另一种选择是 $u=-a_g Z/18$，$Z=A+q^2$。把上式的 $\eta$ 换为 $\psi$、$A$ 换为 $Z$、$N-1$ 换为 $N$ 得 $r_Z$。此时有额外的质量项，
$$
 C_u=-\tfrac{a_g}{18}E[2\tau q+\tfrac13\int\psi^3]
    =-\tfrac{a_g}{18}(6a_g E G-4\tau m).
$$
最后一步只用 $E b_0=0$。所以
$$
 \boxed{c V E r_Z^2\ \ge\
 [\Lambda+a_g^2 E G/3-2a_g\tau m/9]^2 .}
$$
这些是当前模型的有限维恒等式和可否证约束，不假设空间平均的方差按 $1/V$ 衰减。分解保留真实均值的正负，尤其不能预设负质量下 $\tau m$ 的符号。

## 3　为何全补空间的一致条件强制性可能失败

考虑协作者提出的充分条件 $E\operatorname{Var}(u\mid q)\le C V^{-1}E\|\nabla_\eta u\|^2$。对 $k\ne0$，平移对称给 $E[\widehat\psi_k\mid q]=0$。分别取实虚部再相加即得 $C\ge V S_k$。若原 $\xi/L$ 有界且 $VS\to\infty$，由 [差荷文 §3](../critical.md)，即使只用 $k=a$ 也排除统一常数。该反例对含全梯度的版本同样有效。它排除这条全空间充分路线，没有否定特定源的 Poisson 配对有界。

实际 $QF$ 与相对 $q$ 得分在平移及立方群下不变。可以仅在该子空间寻找试探。此时以上单腿不适用，但另有必要条件。取 $B=\sum_{k\in\mathcal O_+}|\widehat\psi_k|^2$，$\mathcal O_+$ 是一个非零立方轨道每对共轭取其一。$\|\nabla_\eta B\|^2=2B$，故
$$
 C\ge V E\operatorname{Var}(B\mid q)/(2 E B).
$$
若第一轨道的条件功率涨落与 $S_a^2$ 同阶，该较小空间的纯 $\eta$ 梯度条件也失败。这里未对条件功率涨落假定非退化，且此末条不能排除含 $q$ 导数的条件中心化强制性。
