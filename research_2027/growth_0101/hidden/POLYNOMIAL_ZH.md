# 只用当前非零模做一元多项式估计

对原模型的两个深点，只删零模。记 $f_Y(u)=b_q(Y+u)$，
$d_Y(u)=(\mathcal L b_q)(Y+u)$，生成元使用完整原场含零模的热迹。
取
$$
  \widehat q_{\rm alg}(Y)=
  \max\operatorname*{argmin}_{0\le u\le3}
      \{|f_Y(u)|+|d_Y(u)|-10^{-6}u\}.
$$
这是由单帧直接得到的确定计算。$f_Y$ 至多三次，$d_Y$ 至多五次。
取端点、两个非零多项式的实根及每个定号区间中目标函数的导数实根，
比较有限个值即可。若有恒零项或恒值区间，则忽略恒零项并保留区间端点。

用[时间位移记号](../analysis/SPEED_ZH.md)，充分大固定 $T$ 时
$$
       E_\mu |q-\widehat q_{\rm alg}(Y)|^2\le C(U_T/V)^{1/5}.
$$
它与[转移半群估计量](DECODER_ZH.md)的区别在于完全免去未来转移计算，
误差界的指数也不同。

**证明。** 设 $R_Y(u)=|f_Y(u)|+|d_Y(u)|$。
真实 $q$ 大于 3 的部分由[单帧热幅](../phases/FRAME_ZH.md)及四矩处理，
第一点低于 $.40$、第二点低于 $.02$ 的部分用[正偏置](SHARED_ZH.md)
和 $U_T/V$ 处理（先限于固定四矩球）。
记 $v=\widehat q_{\rm alg}(Y)$。若 $v\le q$，则
$10^{-6}(q-v)\le R_Y(q)$。若 $v>q$，令 $r=v-q$。
除指数小事件外有
$$
                 r\le30000[R_Y(q)+R_Y(v)].                         \tag{1}
$$
第一点由 $A>.798$ 和同帧割线 $\lambda>.003$ 即得。
第二点用 [SHARED_ZH.md 式 (4)](SHARED_ZH.md)，取 $q_2=q,q_1=v$。
若 $|\lambda|\ge10^{-4}$ 用 $r|\lambda|=|f_Y(q)-f_Y(v)|$。
若 $|f_Y(q)|\ge10^{-4}$ 用 $r\le3$。
其余情形 $Z_2\le1.405$，故同帧式 (2) 的热探针约束适用，
取其中 $\epsilon=10^{-6}$。直接有
$$
 C_3=18aG+qv(q+v)-18q\lambda-18f_Y(q)\ge 5.6G-.008 .
$$
在式 (4) 乘 3 的下界中，低模余项
$-3(\beta-Z_1/6)\lambda-m f_Y(q)$ 绝对值小于 $.002$，
因为 $Z_1\le 9+1.405$，$m\le3$。
$C_3/2-2aG\ge0$，$|C_K|\le\sqrt{(Q_Y-A^2)(G-.395)}+.001$。
按该文的平方配方，充分大盒上
$$
 3\frac{d_Y(v)-d_Y(q)}{r}
 \ge 9\cdot .395-4.19-.234\cdot 1.42+
    .132\frac{(5.6\cdot .395-.008)^2-10^{-6}}{1.42-.84}-.003>.12 .
$$
这给出 (1)，无需假定合成的 $Y+v$ 属于真稳态。
极小性给 $R_Y(v)\le R_Y(q)+10^{-6}r$，故 (1) 可吸收末项。
得到 $E|q-v|^2\le C(E b_q^2+E|\mathcal L b_q|^2+U_T/V)$。

最后用[真实轨道时间模](../gradient/NOLOG_ZH.md)式 (1)，按
[TIME_ZH.md 第 3 节](TIME_ZH.md) 得
$E|\mathcal L b_q(X_t)-\mathcal L b_q(X_0)|^2\le Ct$。
在 [SHARED_ZH.md 第 3 节](SHARED_ZH.md) 的二阶时间差中取
$h=\min(1/2,T/4,(U_T/V)^{1/5})$，便有
$E b_q^2+E|\mathcal L b_q|^2\le C(U_T/V)^{1/5}$，证毕。
