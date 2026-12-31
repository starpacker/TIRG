# 不含高切向逆算子的真实低频易感度公式

沿用[条件得分公式](FILTER_ZH.md)。$\mathcal W=(B,W)$ 是原全部驱动，$X_0\sim\mu$，$\mathcal F_t=\sigma(X_0,\mathcal W_{[0,t]})$，$\mathcal Y_t=\sigma(X_0,Y_{[0,t]})$。$\widehat h_t^0=E[h_t\mid\mathcal Y_t]$，$I_t=(Y_t-Y_0-\int_0^t\widehat h_s^0ds)/\sqrt{2D}$ 是 $\mathcal Y_t$ 的创新 Brownian 运动。固定盒内任意 $T>0$，$e$ 为低空间单位方向。

**结论。** 只需变动低坐标，无需求解高块切向驱动或高块逆算子，即可精确表示原易感度。低变动可使用真实全历史，不能将其限制为确定性函数。公式将高频后验和真正的有号反馈直接放到同一个平方中。

## 1. 只测试低坐标，允许方向随真实全轨变化

取 $\mathcal F_t$ 适应的低向量 $v_t=\int_0^t w_s ds$，其中 $w$ 可预测且 $E\int_0^T\|w_s\|^4ds<\infty$。将低向量补零到全空间，置
$$
 p_s=\dot v_s-Db(X_s)v_s,\qquad
 M_t^v=\int_0^t p_s\cdot d\mathcal W_s,\quad
 \widehat M_t^v=E[M_t^v\mid\mathcal Y_t].
$$
注意 $p_H=-P_H Db\,v$ 通常不为零。定义
$$
 \begin{aligned}
 U_s(v)={}&E[P_Lp_s\mid\mathcal Y_s]
      +\frac{1}{\sqrt{2D}}\operatorname{Cov}(h_s,M_s^v\mid\mathcal Y_s),\\
 \mathcal D_T(v)={}&\int_0^T E\|U_s(v)\|^2ds\\
   ={}&E\int_0^T\|p_s\|^2ds
       -E\,\operatorname{Var}(M_T^v\mid\mathcal Y_T).
 \end{aligned}                                                        \tag{1}
$$
协方差为列向量。符号为正，源为 $\dot v-Db\,v$。定义
$$
 \boxed{\ 
 \frac{E\operatorname{Var}(\langle e,Y_T\rangle\mid X_0)}{2D}
  =\sup_{v:\mathcal D_T(v)>0}
       \frac{|E\langle e,v_T\rangle|^2}{\mathcal D_T(v)} .\ }          \tag{2}
$$
这里左边是归一化的条件方差。对固定盒先送 $T\to\infty$，左边收敛至 $V\operatorname{Var}_\mu(\langle e,X\rangle)/2$。因此对一族盒长和质量，零模或选定低模的中心化易感度一致有界，当且仅当存在共同常数 $C$ 使
$$
 |E\langle e,v_T\rangle|^2\le C\int_0^T E\|U_s(v)\|^2ds               \tag{3}
$$
对任意盒、任意 $T$ 和上述低变动成立。左端可在上确界中固定为 1。易感度发散等价于存在一列归一化低变动令右边积分趋于零。

## 2. 创新投影和高变动的消失

先取 $\dot v$ 有界。$\widehat M^v$ 是 $\mathcal Y$ 鞅。低路径对参考 Brownian 路径有正密度，故创新享有鞅表示性质，可由参考律下表示和密度换测度直接给出。对任一有界低滤过可预测过程 $q$，
$$
 E\!\left[M_T^v\int_0^T q_s\cdot dI_s\right]
 =E\int_0^T q_s\cdot
       \left(P_Lp_s+\frac{(h_s-\widehat h_s^0)M_s^v}{\sqrt{2D}}\right)ds .
$$
事实上 $dI_s=dB_s+(h_s-\widehat h_s^0)ds/\sqrt{2D}$，在有限变差项中用全滤过的鞅性将 $M_T^v$ 换成 $M_s^v$。所以 $\widehat M_T^v=\int_0^T U_s(v)\cdot dI_s$，由全方差和两次 Itô 等距得 (1)。一般 $w$ 在时空四范数中截断，固定盒所有状态矩有限，因此 $p$ 在二范数中、$M$ 在鞅二范数中收敛。协方差在时空一范数中收敛，投影得分的积分核在二范数中收敛，故结论相同。

对任意适应全空间绝对连续方向 $d$，$d_0=0$，$\dot d$ 在上述四范数类中，令 $p^d=\dot d-Db\,d$，仍按同一公式构造 $M^d$。对有界光滑柱函数 $F(X_0,Y_{t_1},\ldots,Y_{t_m})$，有
$$
 E[F M_T^d]=\sqrt{2D}\,E\sum_j \langle\partial_j F,P_L d_{t_j}\rangle .   \tag{4}
$$
这是对原 Brownian 运动的适应分部。沿噪声控制 $p^d$ 的线性化解满足 $\dot z=Db\,z+\sqrt{2D}p^d$，$z_0=0$，恰为 $z=\sqrt{2D}d$。不对适应积分的方向再求导。固定时长流导数由共同度量的 $e^{\beta T}/\sqrt{.85}$ 一致上界控制，故可先对简单适应控制用确定方向分部，再作二范数逼近。确定方向的流微分由路径上的变分方程及同噪比较的差商上界给出，原未截断方程满足该界。

于是对**纯高方向** $d$，有 $E[M_T^d\mid\mathcal Y_T]=0$，因为柱函数稠密。换言之，任意全方向与其低投影有完全相同的低历史得分。这个结论没有把条件化后的高噪声当作自由 Brownian。

## 3. 为什么上确界能取到

令 $F=\langle e,Y_T\rangle$，$Z=F-E[F\mid X_0]$。由截断，(4) 仍适用于此线性 $F$。又 $E[M_T^v\mid X_0]=0$，所以
$$
 \sqrt{2D}\, E\langle e,v_T\rangle=E[Z\widehat M_T^v].
$$
Cauchy 给 (2) 的一个方向。反之在全滤过下用原标量半群 $P_t$ 取
$$
 Q_s=\sqrt{2D}\,\partial P_{T-s}\langle e,\cdot\rangle(X_s),\qquad
 Z=\int_0^T Q_s\cdot d\mathcal W_s .
$$
固定有限 $T$ 时 $Q$ 一致有界。只在证明可达性时解 $\dot d=Db\,d+Q,\ d_0=0$。同一流导数界使 $d$ 一致有界，$\dot d$ 有有限时空四矩。令 $v=P_L d$。因 $d-v$ 是纯高方向，
$$
 \widehat M_T^v=E[M_T^d\mid\mathcal Y_T]=Z .
$$
这就取到等号。固定盒中心化 $P_T F$ 在二范数中趋零，由原有限盒遍历性和 Poincaré 界即可；于是 $E Z^2=\operatorname{Var}_\mu F-\operatorname{Var}_\mu(P_T F)$ 给出极限及 (3)。

## 4. 两种后验作用不可混同

在 (1) 中，$U_s(v)$ 的第一项保留真实当下反馈，第二项是过去到当前的有号修正。若 $v$ 本身只看低历史，可将 $E[P_Lp_s\mid\mathcal Y_s]$ 写成 $\dot v_s-E[P_L Db\mid\mathcal Y_s]v_s$，但这不是 (2) 的全试探类。另一方面第一个文件的高噪声得分公式控制的是 $h_s-\widehat h_s^0$ 的低带总二矩。它没有控制该残差与累积的 $M_s^v$ 在临界慢时段的相关方向。把条件方差从 (1) 中删去会增大分母，因而只给易感度下界。用这个错误方向不可能证明 (3)。此处尚未证明深负质量下的一致常数，也没有将单模发散直接当作完整临界点。

