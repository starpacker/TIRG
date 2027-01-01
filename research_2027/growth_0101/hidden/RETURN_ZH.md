# 同一剩余场的过去和未来有确定的负反馈项

沿用[剩余场预解算子](VISIBLE_ZH.md)的原模型、固定低频块 $B$、
空间维数 $n=|B|$、$x=LX,Y=HX$ 和固定的 $n$ 维斑块读数 $g(Y)$。
$\mathsf C=E[\cdot\mid Y]$，$\mathsf Q=I-\mathsf C$ 是稳态二范数的正交投影。
设 $P_t$ 为真半群，$K_t=\mathsf C P_t\mathsf C$ 为只保留 $Y$ 的算子，
$R_\alpha=(\alpha-\mathcal L)^{-1}$。
向量内积总是对实坐标求和。下列方向增量下界和上界都使用同一个观测映射，
不需要观察真零模或输入稳态得分。

## 1. 三时刻条件协方差及固定预解算子

记
$$
 M(s,t)= E\langle g(Y_{-s})-E[g(Y_{-s})\mid Y_0],
                g(Y_t)-E[g(Y_t)\mid Y_0]\rangle .
$$
对充分小但固定 $t>0$，或充分大但固定 $\alpha>0$，定义
$$
 B_t=-\frac Vt\,\partial_s M(0+,t),\qquad
 B_\alpha^{\rm res}=-V\alpha^2\int_0^\infty e^{-\alpha t}\partial_s M(0+,t)dt,
 \qquad B_0=-V\partial_s\partial_t M(0+,0+) .
$$

**定理。** $\beta=.15625,.234$ 及整个 $[0,.234]$ 均有
$$
 \boxed{\qquad c H_B-C\le B_\bullet\le C H_B+C,\qquad
   c' B_\bullet-C'\le \Delta_B\le C' B_\bullet+C'.\qquad}          \tag{1}
$$
$B_\bullet$ 可取上述三个量中的任一个。故当隐藏方差在热尺度下发散时，
过去和未来的条件协方差在短过去一侧有严格负的导数。
固定未来时刻和带指数权的整个未来都能检出。
此处只在固定盒内取过去一侧的导数。没有假定投影后的过程是 Markov 过程。

设 $\bar L=K'_{0+}$，$\bar L^*=(K^*)'_{0+}$，
$\bar R_\alpha=\int_0^\infty e^{-\alpha t}K_tdt$
作用于剩余场函数。则
$$
 \boxed{\quad
 B_\alpha^{\rm res}=V\alpha^2\big[
    \langle\bar L^*g,\bar R_\alpha g\rangle
   -\langle g,(\alpha\bar R_\alpha-I)g\rangle\big].
 \quad}                                                           \tag{2}
$$
第二项只需一个标量观测的时间谱。
若 $\sigma_g$ 是 $g$ 中心化时间谱的迹乘 $V$，
则 $-V\langle g,(\alpha\bar R_\alpha-I)g\rangle
=\int \omega^2/(\alpha^2+\omega^2)\,d\sigma_g$。
第一项只需反向条件导数与正向预解算子的配对。
式 (1) 给出了这两个可能很大的量**有号相加后**对 $\Delta_B$ 的真实下界。
两项单独取绝对值会失去这种信息。
若 $K_t$ 本身就是半群，则由定义 $M=0$，所以该部分方向增量有界。

## 2. 条件正反导数中，得分只支付热尺度

完整 Markov 过程的过去与未来在给定 $X_0$ 后独立。
由此和平稳性，
$$
 M(s,t)=\langle\mathsf Q P_s^*g,\mathsf Q P_t g\rangle
       =\langle g,(K_{s+t}-K_s K_t)g\rangle.
$$
因而
$$
 \partial_s M(0+,t)=\langle\mathsf Q\mathcal L^*g,\mathsf Q P_tg\rangle.
$$
固定盒下 $g$ 光滑有界且前两阶导数有界，漂移和得分平方可积，
原生成元和反演生成元作用在 $g$ 上都属于 $L^2(\mu)$。
可由平稳正反过程的 Itô 公式及强连续性得到两个右导数。
对第二种表达式微分后作 Laplace 积分，
$\int_0^\infty e^{-\alpha t}K'_t g\,dt=\alpha\bar R_\alpha g-g$，
故得 (2)。这里没有把 $\bar R_\alpha$ 换成 $(\alpha-\bar L)^{-1}$。

设 $s_X=\partial\log\rho$ 为完整稳态得分，记
$$
     Z=\mathsf Q\mathcal Lg=\partial g(Y)[\mathsf Q Hb],\qquad
     A=D\,\partial g(Y)[\mathsf Q Hs_X].
$$
真实反向漂移是 $-b+2D s_X$，扩散项在 $\mathsf Q$ 下消失，故
$\mathsf Q\mathcal L^*g=-Z+2A$。
对 $\partial g$ 的任一行 $\zeta$，空间上确界、物理梯度上确界
以及场坐标导数的算子范数均一致有界。
前两项用斑块平滑核及其一阶导数的一范数，
低秩扣除项由固定长波基控制。后一项见[读数证明第 2 节](VISIBLE_ZH.md)。
于是按[带散度分部](../../collective_0101/analysis/CURRENT_ZH.md)式 (4)，
$E|\operatorname{div}_Y\zeta+\zeta\cdot Hs_X|^2\le CV$。
散度只依赖 $Y$，条件中心化后完全消失。
所以
$$
  V\|A\|_2^2\le C,\qquad c H_B-Ce^{-cV}\le V\|Z\|_2^2\le C H_B+Ce^{-cV}.
                                                                    \tag{3}
$$
后两式对同一 $Y$ 下条件独立的两份候选块取平方差。
下界用[读数证明式 (6)](VISIBLE_ZH.md)，上界由漂移割线的一致二范数界。
好集合外用势能指数尾和热斑块例外概率，所有多项式因子可吸收。
因此 $B_0=V\|Z\|_2^2-2V\langle A,Z\rangle$，
其中有号误差至多 $C(1+\sqrt{H_B})$，这已证明第一种极限结论。

## 3. 未来时间可固定，或改用单一 Laplace 参数

定义
$$
 Z_t=t^{-1}\mathsf Q P_tg,\qquad Z_\alpha^{\rm res}=\alpha^2\mathsf Q R_\alpha g .
$$
再次给定同一 $Y$ 取两份条件独立样本。
在好集合的候选球内，对[短时变分式 (7)](VISIBLE_ZH.md)沿两点间线段积分。
时间误差是 $C t^{3/2}$ **乘以两份被删块的距离**。
对 Laplace 读数用同一积分和一阶传播尾界。因此
$$
 \begin{aligned}
  \sqrt V\|Z_t-Z\|_2&\le C\sqrt{t}\sqrt{H_B}+C_t e^{-cV},\\
  \sqrt V\|Z_\alpha^{\rm res}-Z\|_2
      &\le C\alpha^{-1/2}\sqrt{H_B}+C_\alpha e^{-cV}.
 \end{aligned}                                                      \tag{4}
$$
例外项常数允许依赖所选固定参数。这里先固定任一所需的小 $t$ 或大 $\alpha$，
再取大盒，未在例外项上声称无条件的参数一致性。

写 $Z_\bullet$ 为这两个量之一，$\delta_\bullet=\sqrt t$ 或 $\alpha^{-1/2}$。
由 $B_\bullet=V\langle Z-2A,Z_\bullet\rangle$ 和 (3)、(4)，
$$
       |B_\bullet-V\|Z\|_2^2|
          \le C\delta_\bullet H_B+C(1+\sqrt{H_B})+C_\bullet e^{-c'V}.
$$
先把 $C\delta_\bullet$ 选到小于 (3) 下界系数的一半，
再用 Young 吸收平方根项，得到 (1) 的第一组不等式。
第二组由[原始方向增量定理](../../collective_0101/analysis/RAW_ZH.md)得到。
式 (2) 给出单一真实投影预解算子及反向导数的判据，
没有证明其有号差为次体积量，也没有据此认定移动临界点存在或不存在。
