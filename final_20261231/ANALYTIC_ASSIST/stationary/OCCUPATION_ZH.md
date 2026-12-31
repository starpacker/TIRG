# 全深窗中，临界响应必须选择怎样的时空位置

保持原 M1、零外场、固定驱动、真实尖球与噪声。采用[有号路径](../new_hypo/SIGNED_PATH_ZH.md)记号，空间平均为 $dy$。$R$ 充分大，$0\le\beta=-\tau\le.234$，包括 $.15625,.234$。

**判定**　从任意初态出发，若切向的归一化轮廓过于平坦，或与真实有号势的空间反相关不足，这一部分的增长因子在任意固定正阶矩中均一致指数衰减。方向甚至可在看完轨迹后选。可以从静态易感度公式中去掉这些路径，平方根尺度误差一致有界。余下路径的符号不能丢掉。

设 $\mathcal J_r$ 为沿真过程的切向矩阵，$v_r=\mathcal J_r v_0$。给单位 $v_0$ 定义
$$
 p_r=v_r/\|v_r\|,\quad U_r=X_r^2-6aKX_r,\quad Z_r=\int X_r^2dy,\quad
 C_r=\int (1-p_r^2)(U_r-Z_r)dy .
$$
记 $\overline F=T^{-1}\int_0^T F_r\,dr$。另取 $s=.065$，$M=(I-sK)^{-1}$，令 $\pi_r=(Mv_r)^2/\|Mv_r\|^2$。以下三个条件满足任一个即记为事件 $\mathcal B_T(v_0)$。
$$
\begin{split}
 &\overline{C-54\|\nabla p\|^2}\le 1.03 ,\\
 &\overline{\int(p^2-1)^2dy}\le .045 ,\\
 &\overline{\tfrac12\int|\pi-1|dy}\le .015 .
\end{split}                                                        \tag{1}
$$
则对任意固定 $b>0$，存在 $c_b>0,L_b<\infty$，使
$$
 \sup_{x} E_x\sup_{\|v_0\|=1}
   \left[\|\mathcal J_T v_0\|^b{\bf1}_{\mathcal B_T(v_0)}\right]
       \le L_b e^{-c_b T}.                                            \tag{2}
$$
第一行的 $1.03$ 可取任意严格小于 $1.04$ 的常数。后二者约束两种不同度量下的空间分布。

## 1. 耗费次体积熵的路径偏置不能取消全局热激发

取任意序列 $R,T\to\infty$，质量收敛到 $\beta$，任意初态。令 $\mathbb Q$ 是对原噪声路径律的任意偏置，满足
$$
 H(\mathbb Q\mid\mathbb P_x)/(VT)\to0 .
$$
若初态随机，只需在其自身初态律下计算条件路径熵的平均。以下 $\langle\cdot\rangle_I$ 表示在 $\mathbb Q$、保留的时段 $I$（按 $|I|$ 归一）和空间上的平均。

可以从 $[0,T]$ 中去掉占比趋零的时段，保留的 $I$ 是 $o(T)$ 段区间的并，且取子列后
$$
 \begin{aligned}
 z&=\lim\langle X^2\rangle_I,\quad
 Q=\lim\langle X^4\rangle_I,\quad G=\lim\langle|\nabla X|^2\rangle_I,\\
 r&=z-6\beta\ge1.04,\qquad Q-z^2\le12.5+3.5(r-1.04),\qquad G<.5.
 \end{aligned}                                                       \tag{3}
$$
这也适用于依赖未来的路径事件条件化。

由条件密度鞅表示，在 $\mathbb Q$ 下 $X$ 的漂移增加适应项 $F$，满足 $E_{\mathbb Q}\int_0^T\|F\|^2=o(T)$，见[条件熵式 (5)](../new_hypo/SIGNED_PATH_ZH.md)。将时间分成长 $H$ 的整段，余段丢掉。每段从当前初值以同一新 Brownian 运动运行无控制参考 $Y$。真场割线耗散给差 $\delta=X-Y$
$$
 \tfrac12\frac{d}{dt}\|\delta\|_M^2
 \le\beta\|\delta\|_M^2-.00932\int\delta^4dy+\langle M\delta,F\rangle .
$$
见[原场割线式 (4)](../moving_static/EXPLICIT_ZH.md)，此处的割线配方不需要小质量。每段起点差为零。Young、Gronwall 再积分，得
$$
 \sum_{\rm blocks} E_{\mathbb Q}\int_{\rm block}\int\delta^4dy\,dt
 \le C_H E_{\mathbb Q}\int_0^T\|F\|^2dt ,
$$
$C_H$ 与体积及起点无关。选择 $H\to\infty$ 充分慢，使 $H/T\to0$ 且右侧为 $o(T)$。每整段丢掉首个时间单位。剩下的 $Y$ 的平均律恰是以各段初态分布的等权混合为初值、运行原动力学后对 $[1,H]$ 的时间平均，因新 Brownian 增量与段起点独立。各段无需相互独立。

混合初值适用[均方及四矩证书](../fixed_bias/CLOCK_GAP_ZH.md)第 1 节。[单点推导](../fixed_bias/BIAS_ZH.md)第 1–3 节的端点矩有界只从时刻 1 起使用，所得 virial、壳 Fisher 和偏度检验均是任意初态的时间平均极限。四阶矩上界由同一 virial 和壳检验消元，未用任意初态在时刻零的四矩。因此两式同时适用于上述混合。由割线四阶差及带限二范数收缩，$X$ 的相应矩有相同极限。最后由 virial，
$$
 Q+162G\le 18(4\pi/3)+18\beta z+9a\sqrt{(Q-z^2)G},
 \qquad
 (162-81a^2/4)G\le18(4\pi/3)+81\beta^2 .
$$
这给出 (3)。

## 2. 逐轨道有号功率与体积大偏差

空间分部给出**精确**增长率
$$
 6\,\partial_r\log\|v_r\|
 =6\beta-Z_r+C_r-54\|\nabla p_r\|^2.                               \tag{4}
$$
这里真实主动项来自 $2a\int p\nabla X\cdot\nabla p=a\int p^2KX$。由 $M$ 度量的耗散与范数等价，在任一时间段 $J$ 上的欧氏对数增量至多为 $\beta |J|+\frac12\log(1/.935)$。在第 1 节所丢时段上全加起来是 $o(T)$。

我们证明存在常数 $\delta,c>0$，在全部充分大的 $R,T$ 下，
$$
 \sup_x\mathbb P_x\{\exists v_0,\ \|v_0\|=1,\ \mathcal B_T(v_0),\
           \log\|\mathcal J_T v_0\|\ge-\delta T\}\le e^{-c VT}.         \tag{5}
$$
若不然，沿一列 $R,T\to\infty$ 可取 $\delta\to0$，事件的负对数概率为 $o(VT)$。对三个分支取并集界后可保留同一分支。条件化到该事件即得第 1 节的 $\mathbb Q$。方向可依赖整条路径，因有限时间切向可逆，方向条件连续，单位球紧，所需最大值可测。也可在可数稠密方向中取满足所有不等式至 $o(1)$ 归一误差的首个方向。只在 (4) 等逐路径公式中使用此选择。

* 第一分支直接对 (4) 取完整时间平均。$Z\ge0$，故仅在 $I$ 上保留下界即有 $6\beta+1.03\ge z$，矛盾。
* 第二分支仅在 $I$ 上使用 (4)，丢掉的时间按上面的逐段界处理。记 $x_*=r-1.04\ge0$。由 Cauchy 和 $E_I\|KX\|^2\le E_I\|\nabla X\|^2$ 得
$$
 1.04+x_* \le\liminf E_I C
 \le\limsup E_I C
 \le \sqrt{.045}\,\big(\sqrt{12.5+3.5x_*}+6a\sqrt{.5}\big).
$$
此处 $E_I$ 包括路径与时间平均。因为去掉每时刻空间均值只会减小平方，$X^2-Z$ 的二矩至多为全时空方差。右端在零点小于 $1.04$，斜率一直小于 1。

* 第三分支直接对 $M$ 范数用 [R153 式 (1)](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)。因 $\|Mv\|^2\ge\|v\|_M^2$，
$$
 \partial_r\log\|v_r\|_M\le\beta-\tfrac{.74}{6}\int X_r^2\pi_rdy .
$$
$0\le(1-\pi)_+\le1$，且其空间积分恰为总变差。非负耗散只保留 $I$，Cauchy 得
$$
 z-6\beta/.74\le \sqrt{.015}\sqrt{z^2+12.5+3.5x_*}.
$$
固定 $x_*$ 最不利是 $\beta=.234$。此时 $x_*=0$ 已矛盾，且根号项关于 $x_*$ 的斜率小于 1，因 $12.5>3.5(1.04+6\cdot.234)+3.5^2/4$。三处均有严格余量，见[有理数复核](check_occupation.py)。

这证明 (5)。事件之外按 $e^{-b\delta T}$ 估计，事件之内用 $.935^{-b/2} e^{b\beta T}$，即得 (2)。任意固定有界时段用后一界并增大前因子。

## 3. 直接回到真实易感度

令 $e$ 是任意规范实读出方向，$u_T(x)=\partial P_T\langle e,X\rangle(x)$，在其非零处取 $v_0(x)=u_T(x)/\|u_T(x)\|$，其余任取单位方向。定义
$$
 g_T(x)= E_x[\langle e,\mathcal J_T v_0(x)\rangle
                      {\bf1}_{\mathcal B_T(v_0(x))^c}] .
$$
不加指示函数的期望恰为 $\|u_T(x)\|$。于是由 (2) 和稳态平方公式，
$$
 \left|\sqrt{\chi_e}-\left(2\int_0^\infty E_\mu |g_T|^2\,dT\right)^{1/2}\right|
 \le C
$$
对盒长及质量一致。结论同时处理原热噪声与真实跨模反馈，未把高频按独立条件场替换。三个条件的补集允许强烈偏向弱场位置的响应。该部分仍保留可能的有号抵消，本篇没有排除它导致的临界性。
