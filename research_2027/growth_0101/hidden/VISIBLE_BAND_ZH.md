# 七维整块也可用剩余场的中频时间谱控制

沿用 [VISIBLE_ZH.md](VISIBLE_ZH.md)，对两个深点及整个 $[0,.234]$
都可同时删除零模和完整第一壳。更一般地，取任一固定整数频标块。
记 $g(Y)$ 为该文固定的 $n$ 个有界斑块读数，
$\sigma_g$ 为其真实中心化时间谱的迹乘 $V$。
本篇只涉及剩余场时间谱，无需测量完整低模的时间谱。

**定理。** 对任意固定整数 $N\ge1$，有
$$
 \boxed{\quad H_B+\Delta_B
    \le C_N\left(1+\int \frac{\omega^2}{(1+\omega^2)^N}\,d\sigma_g(\omega)\right).
       \quad}                                                      \tag{1}
$$
同一个 $g$ 对所有 $N$ 成立。若 $H_B/V$ 有正下界，
必有一段远离零且上端有限的**固定**物理频带，$g$ 在该频带的
真实谱质量（不乘 $V$）有正下界。因为 $g$ 有界，取 $N=2$ 后
两端的权重对所有盒同时可压到任意小。式 (1) 未对该频带本身作小量假设。

**证明。** 任取光滑非负 $w$ 支撑紧含于 $(1/4,3/4)$，
$\int w=1$。对固定充分小 $h>0$，取
$$
 k_h(t)=-h^{-1}w'(t/h),\qquad Z_h=\int_0^h k_h(t)g(Y_t)dt .
$$
则 $\int k_h=0$，$\int t k_h(t)dt=h$，$\int|k_h|=\|w'\|_1$。
在 [VISIBLE_ZH.md 式 (7)](VISIBLE_ZH.md) 沿任意两候选间线段积分，
再乘 $k_h$ 积分，得
$$
 \bar Z_h(Y+x)-\bar Z_h(Y+x')=
 h\partial g(Y)[H(b(Y+x)-b(Y+x'))]+O(h^{3/2})\|x-x'\|,
$$
其中 $\bar Z_h(X_0)=E[Z_h\mid X_0]$。
故该文式 (6) 仍给出统一的同快照正下界。
由 Minkowski，热误差仍是 $E\|Z_h-\bar Z_h\|^2\le C_h/V$。
与原证明相同，得更精确的两侧比较
$$
 c H_B-C\le V E\|Z_h-E[Z_h\mid Y_0]\|^2\le C H_B+C .
$$
中项至多 $V E\|Z_h\|^2=\int |\widehat k_h|^2d\sigma_g$。
傅里叶变换因零积分而在原点消失，因光滑紧支而在无穷远任意次衰减。
这证明 (1)。

## 一段复预解算子的有号下界

对同一读数，记 $M(s,t)$ 为[过去和未来的条件协方差](RETURN_ZH.md)。
取固定充分大的 $\alpha$，对每个 $|\omega|\le\alpha/2$，定义
$$
 B_{\alpha,\omega}
   =-V\alpha^2\int_0^\infty e^{-\alpha t}\cos(\omega t)
                                   \partial_s M(0+,t)dt .
$$
有对整个频率区间一致的
$$
 c H_B-C\le B_{\alpha,\omega}\le C H_B+C,\qquad
                     \Delta_B\ge c' B_{\alpha,\omega}-C' .          \tag{2}
$$
确实 [RETURN_ZH.md 式 (4)](RETURN_ZH.md) 的误差估计只用权绝对值。
将 $\alpha^2\mathsf Q R_\alpha g$ 换成
$\alpha^2\mathsf Q\operatorname{Re} R_{\alpha+i\omega}g$ 时，
$Z=\mathsf Q\mathcal Lg$ 的系数换成
$$
  \alpha^2\int_0^\infty t e^{-\alpha t}\cos(\omega t)dt
     =\frac{1-(\omega/\alpha)^2}{(1+(\omega/\alpha)^2)^2}\ge12/25.
$$
故原正下界仍可统一吸收误差。若
$\bar R_z=\int_0^\infty e^{-zt}K_tdt$，$z=\alpha+i\omega$，则
$$
 B_{\alpha,\omega}
   =V\alpha^2\operatorname{Re}
    \left[\langle\bar L^*g,\bar R_zg\rangle-
           \langle g,(z\bar R_z-I)g\rangle\right].
$$
内积对第二变量线性。这是由单帧条件预测算子给出的精确有号差。
$\alpha$ 在这里保持充分大，式 (2) 不能外推到虚轴的任意窄谱窗。
