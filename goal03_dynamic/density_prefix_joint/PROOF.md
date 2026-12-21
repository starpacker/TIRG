# 五帧方向 KL 的后验尾与显式概率流

原三维有限盒中，时间反演奇流的显式部分比未知余速有更强的矩控制。利用这一差异，连续稳态的五帧 KL 后验尾费降为 **.000144846 nat**。沿用[同一相机、同一曝光与同一 JS 价格](../density_movie_sector/REPORT.md)，A、B 上端分别为 **.001080841、.001159667 nat**。上端本身不判断哪一台相机更好。

令 \(T=.016,\ R=4{\rm JS}_{\rm vis}/T\)，vis 仍表示原三对可见模的无噪连续记录。下述[通用上包](checked.json)适用于任何有效的 R 上端，
\[
 D_{\rm cam}\le T(1.026116192377762628\,R+.009052863910676907).
\]
证明保留[原全场后验](../density_prefix/PROOF.md)、[原密度半径](../density_mark_center/mass_checked.json)、[原二形式](../density_multiplier_t/PROOF.md)及 JS 预算的条件。本节新增随机事件为零。这里只比较连续、平稳、固定驱动的两条方向律，启动、离散时间步和临界外推尚须另证。

## 1　JS 系数用后验全区间的积分

正反两律以等先验混合，\(x\) 为方向符号后验均值。设
\[
 f(x)=2x\operatorname{atanh}x,\qquad
 j(x)=x\operatorname{atanh}x+\tfrac12\log(1-x^2),\qquad
 h(x)=\frac{(x^2-a)_+}{1-a},\quad a=.03 .
\]
在混合律下 f 和 j 的期望分别为两向 KL 的均值和 JS。原相机反序为对合，故两向 KL 相等。沿用[热核证书](../density_prefix_cut/PROOF.md)，取 \(F(0)=F'(0)=0,\ LF=h,\ L=(1-x^2)^2\partial_{xx}/4\)。

对 \(0<x<1\)，\((f-F)''/(4j'')=1/(1-\min(x^2,a))\) 单调，连续积分两次保比值单调，因为新比值是原比值在 \([0,x]\) 的正加权平均。故 \(f\le4Jj+F\)，其中
\[
 J=\frac{1}{\log 2}\int_0^1\frac{dt}{(1+t)(1-\min(t^2,a))}
 \le\frac{1-(2a^{3/2}/3-a^2/4)/\log2}{1-a}.
\]
后一步在 \(0\le t\le\sqrt a\) 用 \(1/((1+t)(1-t^2))\ge1-t\)。程序用 \(\log 2<.694\) 和下舍入的 \(\sqrt a\)。后验在投影下取条件均值，j 和 F 凸，故 j 付可见 JS，F 付全场记录。

## 2　条件方向 KL 控制大后验

设全场 \(V=|v|^2\)，其中 \(v=B-\nabla\log\mu\)。令 \(R_s\) 为 L 的单位速后验半群，\(x_t\) 为真实路径段后验，\(d[x]_t=(1-x_t^2)^2V(X_t)dt/2\)。取 \(\ell=1.6\)，
\[
 b(X)=T^{-1}\int_0^T E\!\left[R_{\ell(T-t)}h(x_t)\mid X_t=X\right]dt,
 \qquad b_0=T^{-1}\int_0^T R_{\ell(T-t)}h(0)dt.
\]
沿用热核证书中对 \(R_{\ell(T-t)}F(x_t)\) 的 Itô 公式，得
\[
 T^{-1}EF(x_T)\le\ell b_0+\mu(V-\ell)b.
\]
上式中 \(b\ge b_0\)。理由是对单位速二元高斯观测，给定两似然 \(p,q\)，先验 x 的更新为
\(((1+x)p-(1-x)q)/((1+x)p+(1-x)q)\)。以混合密度加权的 h 为凸函数的透视变换，故 \(R_s h\) 凸。对称性使它在零取最小。因此
\[
 T^{-1}EF(x_T)\le \min(\mu V,\ell)b_0+\mu(V-\ell)_+ b .
\]
具体地，丢去负项得 \(\ell b_0\) 版本，先从 b 中减去 \(b_0\) 再丢去负项得 \(\mu V b_0\) 版本。常数 \(\ell b_0\) 用原热核的 [baseline](../density_prefix_cut/rates.py) 上包。

对 \(h\) 另有 \(h(x)\le\kappa f(x)/2,\ \kappa=.83\)。在 \(z=x^2\in[0,1]\) 上只需
\(a-z+\kappa(1-a)\sum_{j=1}^6 z^j/(2j-1)\ge0\)，程序逐格检查正负单调项，最小余量超过 .00063。由 \(Lf=1\)，有 \(R_s f(x)\le f(x)+s\)。给定 \(X_t=X\) 的前缀倒放，得到以 X 为起点且两漂移互换的实验。先验仍各半，后验反号而 f 不变。因此
\[
 E[f(x_t)\mid X_t=X]\le\tfrac12\int_0^t(P_s^++P_s^-)V(X)\,ds .
\]
这些生成元计算先在场半径、累积能量与 logit 有界的停时内进行。全场正反路径在有限时间局部等价，平稳性给 \(E\int V=T\mu V<\infty\)，让截止趋于无穷，非负 F、f 用 Fatou，热核漂移用 \(|V-\ell|\) 控制。对固定初始 X 的条件式，对 \(\mu\) 几乎处处由同一可积性和分解得到。

设 \(P=T^{-2}\int_0^T(T-s)(P_s^++P_s^-)ds,\ c=\kappa T/4=.00332\)，则
\(0\le b\le\min(1,c(PV+\ell))\)。P 为保持 \(\mu\) 的自伴 Markov 算子。对 \(M=95,\ g(V)=\min((V-\ell)_+,M)\)，由两点重排 \(\mu g(V)PV\le\mu g(V)V\)。故静态余项不超过 \(\mu\phi(V)\)，
\[
 \phi(z)=(z-\ell-M)_++c(z+\ell)g(z).
\]
由于 \(1+cM\ge2c(\ell+M)\)，它是以下直线的上确界，
\[
 0,\quad 2cu z-c(u^2+\ell^2),\quad
 (1+cM)z-M-(1-cM)\ell,\qquad 0\le u\le\ell+M .
\]

## 3　分离真实余速和两种显式矩

沿用[梯度正交与余速球](../density_multiplier_t/PROOF.md)。记 \(U=\delta_\gamma H,\ \xi=\iota_{D-U}H,\ Z=2(v-U)+\xi,\ A=|U|^2,\ G=|\xi|^2,\ m=\gamma A\)。令 \(W=A-m\)，则
\[
 v=U-\xi/2+Z/2,\quad \mu|Z|^2=\mu G\le.006197239411333028,\qquad
 \mu V\le \mu A\le m+\sigma\sqrt{\gamma W^2}\le1.214462267416070967.
\]
这里用 \(\mu U\cdot(v-U)=-\mu|v-U|^2\) 和 \(\sigma=\|d\mu/d\gamma-1\|_2\le.4251917227372341\)。[原二阶预算](../density_prefix/tail.json)给 \(\mu W^2\le .329552169573306159\)。新增[两个矩](moments.json)为
\[
 \mu|W|^3\le1.026589397308764633,\qquad
 \mu G^2\le.004594234076909849 .
\]

**显式二次流。** W 只有二、四阶 Wick 核，均为实标量且总动量为零。[moments.py](moments.py) 在[原四顶点图](../density_prefix/flux.py)中按从前两个点通到后两个点的边数 n 分组。这恰给出 \(\|\Pi_n W^2\|_{2,\gamma}^2\) 的上包，因为每个半图内的收缩留下 n 条未配腿，两个半图的跨边只配同次数。各块和与原四矩互核。然后再乘一次 W。按[正规排序递推](../density_force_p/PROOF.md)的实标量版本，纯产生使用 \(d!\|h_d\|^2\) 作为整阶能量，不除以二，不作圆相位换算。混合转移 \(n\to n+d-2a\) 的上端为
\(\binom da\sqrt{(n)_a(n+d-2a)_{d-a}r_{da}}\)，其中 \(r_{da}\) 是 a 腿展开算子范平方上端。总动量固定时矩阵按共享动量分块，故取[原动量箱](../density_prefix/flux.py)中的最大平方质量即可。非负矩阵作用于各块范上端，输出平方和给 \(\gamma W^6\le4.091489159198138916\)。最后用
\(\mu|W|^3\le\sqrt{\gamma W^2\,\gamma W^4}+\sigma\sqrt{\gamma W^6}\)。

**显式四次修正。** 令 \(V_d\) 为[余速中心](../density_multiplier_t/inputs.json)的 degree 对应上端，d=1 至 8，同一分组给 \(V_d\ge\|\Pi_dG\|_2^2\)。常数项取 \(V_0\ge(\gamma G)^2\)。令 \(P(x)=\sum_d \sqrt{V_d/d!}\,{\rm He}_d(x)\)。乘法公式按共享槽数对每一对核 Cauchy，剩余槽对称化不增范，故 \(\gamma G^4\le E P(N)^4,\ N\sim N(0,1)\)。乘法系数非负，允许向上舍入。于是 \(\mu G^2\le\sum V_d+\sigma\sqrt{E P(N)^4}\)。全过程只对 Z 使用二阶矩。

## 4　全斜率覆盖

取 \(\lambda=2.8,\ d=.00651,\ e=.000724,\ v_0=.0745,\ k=.102\)。对第 2 节每条直线 \(sV-h\) 分别取 \(\eta>0\)，令
\(B=\lambda s/(\lambda-s),\ p=B(1+\eta),\ r=B(1+1/\eta)/4\)。先对 Z 配方再用 Young，有
\[
 sV-h\le \lambda |Z|^2/4 +p A+rG-h .
\]
对 \(w\in\mathbb R\)，\(p w-dw^2-e|w|^3\) 的最大值为 \(t^2(d+2et)\)，其中 \(t=(\sqrt{d^2+3ep}-d)/(3e)\)。所以只须验证
\[
 p m+t^2(d+2et)+(r-v_0)_+^2/(4k)-h\le0 .
\]
这即给出共同上包 \(\lambda |Z|^2/4+dW^2+e|W|^3+v_0G+kG^2\)，上包与 s 无关，可以逐场取上确界。

[price.py](price.py) 将 \(u\in[0,\ell+M]\) 均分为 4096 格，网点的 \(\eta\) 取 \(.045+.12(u/(\ell+M))^{7/10}\)，幂向上舍入至 \(10^{-6}\) 格，末段用比值 2。相邻两条网点直线的线性插值比真直线最多低 \(c(\Delta u)^2/4\)，故所有网点先扣足此额，无需对 \(\eta\) 作插值。另验末段直线。[audit.py](audit.py) 用三次式 \(e t^3+dt^2-pt+Y\) 的判别式独立复核 4098 条直线，\(Y=h-pm-(r-v_0)_+^2/(4k)\) 已在中段扣去插值误差。常数正且判别式负，唯一实根为负。另以单实方向 Hermite 多项式核对六矩、逐阶读取旧分箱及直接积分核对热核。数值积分仅为交叉检查。原权保持不变，没有优化相机或驱动。

从仓库根目录在断言开启下运行，程序默认只读比对。

~~~powershell
python -B -X utf8 goal03_dynamic/density_prefix_joint/moments.py
python -B -X utf8 goal03_dynamic/density_prefix_joint/price.py
python -B -X utf8 goal03_dynamic/density_prefix_joint/audit.py
~~~
