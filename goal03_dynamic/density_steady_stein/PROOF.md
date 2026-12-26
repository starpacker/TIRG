# 相机 A 的稳态生成元修正

零模与可见场同时放大时，真实三次恢复力在生成元中给出负的十次项。用它修正四次漂移矩，不改变真实稳态的期望。计算只需六个可见漂移和零模漂移在测试梯度方向的投影。这个恒等式依赖连续稳态，不能直接用于离散 MH 启动。

## 1　真实生成元

采用实正交 Fourier 坐标，空间内积为归一化积分。设 \(t=X_0\)，\(Z=X-te_0\)，\(Y=\Pi_A Z\)，相机 A 取 \((1,0,0),(1,1,0),(1,2,0)\) 三对实模。令 \(K_i=9|i|^2,\ q_i=2.974+K_i\)，\(K=-\Delta_{\rm space}\)。对应的物理梯度在 Fourier 空间乘 \(3i k\)。输入实数组为 \(z=X-.824e_0\)，第 0 坐标要加回 .824。使用原生成元
\[
 L=\Delta+B\cdot\nabla,\qquad B=-(I+K)X+\Pi\big(.02|\nabla_{\rm space}X|^2-X^3/6\big).
\]
这里的 \(\Delta\) 作用于全场的 123 个实坐标。记
\[
 p=\|Y\|^2,\quad s=\|Z\|^2,\quad j=\langle Y,(K-9)Y\rangle,\quad
 u=.02\langle Z,KZ\rangle-\int Z^3/6,\quad d=\int Y Z^2,\quad
 e=\int Y(.02|\nabla_{\rm space} Z|^2-Z^3/6).
\]
由 \( |\nabla_{\rm space} Z|^2=Z KZ-K(Z^2)/2\)，在 \(e\) 中可把后一个 \(K\) 移到 \(Y\)。投影恒等式为
\[
 B_0=u-(1+s/2)t-t^3/6,\qquad
 \langle Y,B\rangle=e-10p-j-td/2-t^2p/2 .
\]
取非负常数 \(\tau\) 和 \(f=\tau t^8p^2/16\)。零模与可见子空间正交，
\(\Delta p^2=4(6+2)p\)，因此
\[
 Lf=\frac{\tau}{16}\left[56t^6p^2+8t^7B_0p^2+
                  t^8(32p+4p\langle Y,B\rangle)\right]
   =\frac{\tau}{16}\sum_{l=6}^{10} c_l t^l ,
\]
\[
 (c_6,c_7,c_8,c_9,c_{10})
 =\left(56p^2,\;8up^2,\;(32+4e-4j)p-(48+4s)p^2,\;-2dp,\;-\tfrac{10}{3}p^2\right).
\]
全场的高频漂移没有作用在测试函数上。由已证的 [密度二范界](../density_mark_center/mass_checked.json)，所有多项式在 \(\mu\) 下可积。对 \(f\) 乘半径 \(R\) 至 \(2R\) 的光滑截断后取 \(R\to\infty\)，由平稳性和支配收敛得 \(\mu Lf=0\)。故对两方向均有
\[
      \mu \|A_\pm\|^4=\mu H_\pm,\qquad H_\pm=\|A_\pm\|^4+Lf.
\]
负值的 \(H_\pm\) 应在上界方向处理。对 \(\nu_3=w\gamma/Z_3\)、\(M=L_*\log(1+C/w)\)，熵变分和 \(\log x\le x-1\) 给出
\[
 \mu H\le L_*D(\mu\Vert\nu_3)+
  \frac{\gamma[w L_*\,\mathrm{expm1}(\min(H,M)/L_*)]}{Z_3}
  +\gamma(H-M)_++\|d\mu/d\gamma-1\|_2\,\|(H-M)_+\|_{2,\gamma}.
\]
为作有界检验可将分子被积函数从下截到 \(-b\)。若分子的上端为负，分母取上端。此处未对积分另作抽样推断。

## 2　122 维位移的实数包络

设 \(H_1\) 为任一零均值场位移，\(\sum q_i |H_{1,i}|^2\le r^2\)，\(V_1=\Pi_A H_1\)。将 \(m=.289,\ v=.55143,\ w_2=.32588,\ b=\sqrt p,\ a=\sqrt s\)。有
\[
 \|H_1\|_2\le mr,\quad\|\nabla_{\rm space}H_1\|_2\le r,\quad
 \|V_1\|_\infty\le vr,\quad \|Y\|_\infty\le\sqrt6 b,\quad
 \|H_1^2\|_2\le w_2 r^2 .
\]
最后一项按积的总动量 \(k\) 作 Cauchy，每块系数为
\(\sum_{i+j=k,\,i,j\ne0}1/(q_iq_j)\le\sum_{i\ne0}q_i^{-2}<w_2^2\)。
将所有块的余因子求和即得 \(r^4\)。其余常数由 [probe.py](probe.py) 有理核验。

记 \(g_u,g_d,g_e\) 为以下梯度删去零坐标后在 \(q^{-1}\) 度量的范。所有输出都投回原球。
\[
\begin{split}
 \nabla u&=.04 KZ-\tfrac12\Pi Z^2,\\
 \nabla d&=\Pi_A Z^2+2\Pi(YZ),\\
 \nabla e&=\Pi_A(.02|\nabla_{\rm space} Z|^2-Z^3/6)
  +\Pi\left[.02\{K(YZ)+Y KZ-Z KY\}-\tfrac12 Y Z^2\right].
\end{split}
\]
对 \(e\) 的主动项，二阶余量由 \(2\int V_1\nabla Z\cdot\nabla H_1+\int Y|\nabla H_1|^2\) 给出，三阶余量为 \(\int V_1|\nabla H_1|^2\)。其余项逐次展开并用上列空间范，得到
\[
\begin{split}
 |\Delta u|&\le g_u r+(.02+a w_2/2) r^2 + m w_2 r^3/6,\\
 |\Delta d|&\le g_d r+(2 v m a+\sqrt6 b m^2) r^2 +v m^2 r^3,\\
 |\Delta e|&\le g_e r+
 \left[.02(\sqrt6 b+2v\|\nabla_{\rm space}Z\|_2)
     +\tfrac12(v m\|Z^2\|_2+w_2\|YZ\|_2)\right]r^2\\
 &\qquad+\left[.02v+(3va+\sqrt6 b m)w_2/6\right]r^3+v m w_2 r^4/6 .
\end{split}
\]
代码把 \(\sqrt6\) 上舍入至 2.44949。对 \(\sqrt p,\sqrt s,\sqrt j\) 的变化取 \(mr,mr,.86627r\)，后者用 \(\sqrt{36/47.974}\)。下端先截到零再平方，得到 \(p_l,p_h\) 等。按符号取端点包围 \(c_7,c_9\)，保留 \(c_8\) 对同一个 \(p\) 的凹二次式，最小值只看两端，最大值取抛物线顶点夹到区间后的值。这些包络对所有 \(r\ge0\) 作为实数不等式成立。

## 3　接口与核验

调用方先 include [field.c](../density_replica/field.c)，再 include [low_guard.h](low_guard.h)。传入原相机 A 的 [table(0)](../density_replica/core.py)。令 p 指向该表，z 指向长 123 的 binary64 数组。同一中心只需调用一次 low_mode。

    double guard, lo[11], hi[11];
    double point=low_fast(p,z,tau,&guard);
    LowMode u;
    low_mode(p,z,&u);
    low_checked(&u,r,tau,lo,hi);

点值误差为绝对误差 guard。lo、hi 是**已经乘入** \(\tau/16\) 的系数，低于六次者为零，乘回 \(t^l\) 时注意 \(t<0\) 的奇次幂。low_coeff 只作实数公式的近似浮点求值，生产上包应取 low_checked。[舍入说明](ROUNDING.md) 覆盖 \(0\le r\le8.5,\ \|Z\|\le10,\ |t|\le7,\ 0\le\tau\le.1\)。额外数据变换、零模积分和被积函数合成的舍入由调用方处理。

从仓库根目录运行

    python -B -X utf8 goal03_dynamic/density_steady_stein/guard.py
    python -B -X utf8 goal03_dynamic/density_steady_stein/probe.py

程序只在显式给定 --write 时新建回执，拒绝覆盖。原运算的 13³ 网格对所有用到的空间内积精确，每个坐标的 Fourier 次数至多 12，故无非零混叠至常数。[guard.json](guard.json) 核对实际表与双精度保护，[screen.json](screen.json) 含独立复 FFT 和位移检查。试算沿用 [screen.py](../density_replica/screen.py) 的倾斜静态高斯块 0、1、2，无动力学采样。用 \(L_*=160,C=15,\tau=.03\)，两方向的带符号分子约为 .29479 和 .60971，经验尾二范约为 0 和 \(5.99\,10^{-7}\)。同一组点不作修正时经验尾二范约 .361 和 .411。这只表明方向有用，经验零值不能作尾界，也没有消除后验选择的风险。该模块不提供原离散相机的时步、初态或 KL 验收结论。
