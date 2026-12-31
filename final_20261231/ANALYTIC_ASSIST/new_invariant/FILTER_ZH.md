# 真低频历史下的高噪声得分与滤波残差守恒式

**范围。** 原 M1，$0\le\beta=-\tau\le.234$，零场，$a=.18\sqrt3$，尖球与物理噪声不变。这一结果直接针对真实稳态。全低带的不可预测漂移功率受高块切向传递的平方积分控制，跨模的有号乘积在取平方前保留。无需预设低模混合、无相变或任何滤波闭合。不增加积分或读取确认集。

沿用 [R150](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_150_DEEP_MASS_UV_MEMORY_TRUNCATION/REPORT.md)。$V=R^3,D=1/V$，空间用单位 Haar 平均，$K=-\Delta$，$P$ 为球内正交投影。把保留实坐标分为低带 $L$ 和高带 $H$，取 $|k|<1/4$ 在 $L$，其余在 $H$。也允许把更多的高频置入 $L$。$r=\dim L$，$N=\dim P$。令
$$
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\qquad
 X=(Y,Z)=(P_LX,P_HX),\qquad h=P_L b,\quad g=P_H b.
$$
在真实稳态下令 $B,W$ 分别为低、高标准 Brownian 驱动，独立于起点，$dY=h\,dt+\sqrt{2D}\,dB,\ dZ=g\,dt+\sqrt{2D}\,dW$。令
$$
 C_s=P_L Db(X_s)P_H,\qquad
 \partial_s J_{s,u}=P_H Db(X_s)P_H J_{s,u},\quad J_{u,u}=I_H .
$$
$J$ 将**低历史保持不变**，并在真实联合轨道上求值。$C_s$ 包括乘 $-X_s^2/6$ 与 $2a\nabla X_s\cdot\nabla$ 的和。

## 1. 主结果

固定 $T<\infty$。令 $\widehat h_s^0=E[h_s\mid X_0,Y_{[0,s]}]$，先把初态全部交给预测者。定义向量及其投影
$$
 S_u^T=\int_u^T(C_s J_{s,u})^\top dB_s,\qquad
 \overline S_u^T=E[S_u^T\mid X_0,Y_{[0,T]}, W_{[0,u]}].
$$
第一个积分对每个固定 $u$ 是在原正向滤过下的 Itô 积分。第二个量是给定低历史后的高噪声漂移，使用了相对 $u$ 的未来低历史。**精确等式**为
$$
 \boxed{\frac1{2D}\int_0^T E\|h_s-\widehat h_s^0\|^2ds+
 \int_0^T E\|S_u^T-\overline S_u^T\|^2du
 =\int_0^T\!\!\int_0^s E\|C_s J_{s,u}\|_{\rm HS}^2du\,ds .}       \tag{1}
$$
这给出低漂移的滤波残差及其与受条件化高噪声之间的严格分配。不能用独立新高噪声代替这个后验。

另有不交出初态的稳态结论。令 $\widehat h_s=E[h_s\mid Y_{(-\infty,s]}]$，在双边平稳版本上取
$$
 S_0^\infty=\int_0^\infty(C_s J_{s,0})^\top dB_s,\qquad
 \mathcal G=\sigma(X_0,Y_{[0,\infty)}).
$$
则
$$
 \boxed{\frac1{2D}E\|h_0-\widehat h_0\|^2
      =E\|E[S_0^\infty\mid\mathcal G]\|^2
      \le\int_0^\infty E\|C_s J_{s,0}\|_{\rm HS}^2 ds
      \le \frac{E\|C_0\|_{\rm HS}^2}{2\cdot.85\cdot.0855}.}       \tag{2}
$$
特别，对 $N/V\le4.2$ 及上述径向切分，有
$$
 E\|h_0-\widehat h_0\|^2<130\,D r.                              \tag{3}
$$
常数只是粗略外包。(1)–(2) 保留真实条件得分，(3) 按**整个**低块维数计费。不能取 $L$ 为单独零模再套用 (3)，因为那时高块的已证收缩条件失效。

## 2. 低历史的似然和信息

在参考律 $Q$ 下保持起点分布，令 $Y=Y_0+\sqrt{2D}\,B^0$ 及 $W$ 为两份独立驱动，仍按给定 $Y,W$ 解原 $Z$ 方程。固定盒中给定任意有界连续低路径时高方程不爆炸。可用 R150 的单边度量比较 $Z$ 与零，$g(Y,0)$ 在有界时间区间有界，再对 $\|Z\|_M^2$ 用 Itô，$M=(I-.15K)^{-1}$。参考律下每个固定有限时段的所有多项式矩存在，由同一估计、Brownian 最大矩和稳态多项式矩得出。

在 $(X_0,Y,W)$ 空间上，真实律 $\mathbb P$ 对 $Q$ 的密度为
$$
 G_T=\exp\!\left\{\frac1{2D}\int_0^T h_s\cdot dY_s-
                       \frac1{4D}\int_0^T\|h_s\|^2ds\right\}.          \tag{4}
$$
可在全场出球时停止后用 Girsanov。停前变换后的过程与真实过程同律，停前概率随半径增大趋于一，故正的局部鞅期望为一。两律等价，无需对无界三次漂移假设全局 Novikov。$E$ 以下均指真实律。由 $E\int\|h_s\|^2ds<\infty$，有 $E\log G_T=(4D)^{-1}\int E\|h_s\|^2ds$。

记 $I_T=I(W_{[0,T]};Y_{[0,T]}\mid X_0)$。低轨道在自己的滤过加 $X_0$ 后有漂移 $\widehat h_s^0$，由适应投影与二次变差即得。对低轨道的边缘密度作 Brownian 鞅表示，其对数漂移系数必为 $\widehat h_s^0/\sqrt{2D}$，因为半鞅漂移唯一。由正密度先停在密度及其倒数有界的区间，随后用平方可积性去停。由熵链式法则及真实律下 $W$ 与 $X_0$ 独立，
$$
 I_T=\frac1{4D}\int_0^T E\|h_s-\widehat h_s^0\|^2ds .                 \tag{5}
$$

## 3. 精确条件得分

在 (4) 中**固定低历史**，把 $W$ 沿确定性 Cameron–Martin 路径 $\int_0^\cdot v_u\,du$ 平移，$v\in L^2([0,T];H)$。高方程变分给
$$
 \delta h_s=\sqrt{2D}\int_0^s C_s J_{s,u} v_u\,du,\qquad
 \delta\log G_T=\frac1{\sqrt{2D}}\int_0^T \delta h_s\cdot dB_s
       =\int_0^T v_u\cdot S_u^Tdu .                               \tag{6}
$$
这里先从对 $Y$ 积分的导数减去二次代价的导数，剩下**原创新噪声** $dY_s-h_s ds$。最后一步用随机 Fubini。R150 给 $\|J_{s,u}\|_{\rm op}\le .85^{-1/2}e^{-.0855(s-u)}$。因此 $S^T$ 在真实律下的时间平方积分期望有限，其值由 Itô 等距给出 (1) 右边。

以下说明 (6) 足以对未截断密度做高 Brownian 分部。对任意单个确定性方向，参考律下平移量在有界区间变化时，$Z$ 与未平移解之差按 R150 的同噪比较至多为常数乘平移量绝对值和 $\|v\|_2$。一阶变化满足同一界。因此 $h$ 和一阶变化在有界平移区间上有可积的二矩上界。对 (4) 的对数在平移参数上用普通微积分和参考律下的随机 Fubini，得到沿此方向局部绝对连续的版本，指数也沿直线局部绝对连续。相应的方向导数为 $G_T\int v S^T$。其绝对值在 $Q$ 下可积，由 (6) 的真实二矩即得。该直线论证可按 Cameron–Martin 方向的单一 Gaussian 坐标分解，平移过程与候选版本在 Lebesgue 几乎处处的平移参数上一致，由确定平移的等价性和 Fubini 得到。故一维 Gaussian 分部成立，先作坐标截断再去掉截断，因 $W$ 在真实律下仍为 Brownian，坐标乘密度可积。


将 $v$ 取为时间区间 $(p,q]$ 上的单位坐标，乘任意由 $(X_0,Y_{[0,T]},W_{[0,p]})$ 决定的有界测试量 $A$。平移不改变测试量，故逐坐标有
$$
 E[A(W_q-W_p)]= E\left[A\int_p^q S_u^Tdu\right].
$$
于是 $W-\int\overline S^T du$ 在给出 $X_0,Y_{[0,T]}$ 后按高噪声时间滤过为 Brownian，由连续鞅和单位二次变差可知。这里取可预测投影，和给定所列变量的条件期望在 $du\,d\mathbb P$ 意义相同。条件律对 Wiener 律的正密度就是 $G_T/E_Q[G_T\mid X_0,Y]$。再次作 Brownian 鞅表示和停时去截断，得到
$$
 I_T=\tfrac12\int_0^T E\|\overline S_u^T\|^2du .
$$
与 (5) 及平方投影恒等式合并即得 (1)。

## 4. 给出有限初态的代价在单位时间消失

只在本节固定盒长后令 $T\to\infty$。去掉对初态高模的观察，记 $\widehat h_s^{[0]}=E[h_s\mid Y_{[0,s]}]$。和 (5) 同理，
$$
 \frac1{4D}\int_0^T E\|\widehat h_s^0-\widehat h_s^{[0]}\|^2ds
 =I(Z_0;Y_{[0,T]}\mid Y_0)
 \le I(Z_0;Y_{[0,1]},Z_1\mid Y_0),\qquad T\ge1 .
$$
最后一步在 1 时刻用完整 Markov 性。此上界有限。确实，给定 $X_0$，全原路径到同一起点无漂移路径的熵为 $E[\int_0^1\|b\|^2dt\mid X_0]/(4D)$。投影到 $(Y_{[0,1]},Z_1)$ 后，参考末态高坐标是 $N(Z_0,2D I)$。再改参考为 $N(0,2D I)$，平均代价增加 $E[2 Z_0\cdot Z_1-\|Z_0\|^2]/(4D)\le E\|Z_1\|^2/(4D)$。改后的参考只依赖 $Y_0$，故其平均熵上界也控制所需互信息。

由平稳性和递增历史的二范数鞅收敛，(1) 第一项除以 $T$ 趋于 (2) 左端。对于 $\overline S_u^T$，给定 $X_u$ 后，$(Y_{[u,T]},S_u^T)$ 与时刻 $u$ 之前的全部信息条件独立。因此
$$
 E\|\overline S_u^T\|^2
 =E\|E[S_0^{T-u}\mid X_0,Y_{[0,T-u]}]\|^2 .
$$
指数收缩和二矩界保证 $S_0^v\to S_0^\infty$ 于二范数。条件投影收缩及递增信息的鞅收敛再给上式 Cesàro 极限，得到 (2)。

## 5. 维数代价和物理边界

写 $z=E\|X\|^2,\ Q=E\int X^4,\ G=E\|\nabla X\|^2,\ n=N/V$。稳态径向式及分部给
$$
 Q/18+9G=n+\beta z+(a/2)E\langle X^2,KX\rangle
        \le n+\beta z+Q/18+(9a^2/8)G .
$$
取更精细的 $Q-z^2$ 版本，即将 $X^2$ 改为 $X^2-z$ 后应用相同 Young 界，得 $z^2/18+(9-9a^2/8)G\le n+\beta z$，从而 $z<12,\ G<1$。改用 $Q/36+(9a^2/4)G$ 也得 $Q<256$。再直接将 $z<12,G<1,\sqrt Q<16$ 代回最初的等式，有 $Q<172$。对任意低实模 $e_i$，
$$
 C^\top e_i=P_H[(-X^2/6+2aK X)e_i-2a\nabla X\cdot\nabla e_i].
$$
去掉投影再按低实基求平方和。对径向低块，$\sum e_i^2=r$，$\sum e_i\nabla e_i=0$，$\sum\nabla e_i\otimes\nabla e_i=I\,\mathrm{tr}K_L/3$。因而
$$
 E\|C\|_{\rm HS}^2
 \le r(\sqrt Q/6+2a\sqrt G)^2+\frac{4a^2}3 G\,\mathrm{tr}K_L
 < 130\cdot .85\cdot.0855\,r.
$$
代入 (2) 即得 (3)。动力学中未把主动和三次项当成独立变量。仅最后的粗数字界用了绝对值，见[核验脚本](check_filter.py)。

本结论从实际低历史出发，给出了低预测创新之外的漂移残差的来源。低路径的自身滤过表示为 $dY_s=\widehat h_s ds+\sqrt{2D}\,dB_s^{\rm inn}$，$B^{\rm inn}$ 为低滤过中的 Brownian 运动。$\widehat h_s$ 包含原稳态跨模反馈，允许有长记忆。低块维数仍随体积增长，(3) 不能推出零模及其临界时钟有界，也不保证 $\widehat h$ 对低轨的导数具有正阻尼。
