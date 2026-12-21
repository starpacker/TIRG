# 原 A 离散启动的混号投影

**同一驱动号贯穿制备和曝光，原 A 不能辨别这个号，但能看到符号得分与反序通量的乘积。** 在控制真实门、首帧和高次余项后，尚需给这个乘积或等价低次项的相机投影定价。下列结果只涉及原单盒离散启动，未改动原 KL 上端或重开判据。

## 1　共同对数平均

相机三条腿沿第一坐标均为奇整数。整体场反号、相应空间平移半周期，配合噪声的同一等距变换，固定 A 的电影律并交换正负驱动。被动 Gibbs 初始和接受门在变换下不变。因而可以把**整部电影**的两种驱动号等权混合。每一步重新混号会改变实验。

记原接受掩码路径的正反密度为 \(p_\sigma,q_\sigma\)，包含 [48 步制备边缘](../density_mh_observed/PROOF.md)，令 \(p=(p_++p_-)/2\)，q 类同。以 \(\delta\) 表示首端减末端，把 \(\log(\nu_\sigma/\pi)+\sigma h f\cdot G/2-h\|f\|^2/4\) 分成符号偶、奇部分 \(\psi_e,\psi_o\)。\(h=.001,\ G=\nabla V,\ f=.02\Pi|\nabla X|^2\)。则
\[
 \log(p_\sigma/q_\sigma)=a+\sigma Q,\quad
 a=\delta\psi_e,\quad Q=\delta\psi_o+J,\quad
 J=\tfrac12\sum\langle f_i+f_{i+1},X_{i+1}-X_i\rangle.
\]
拒绝转移在每个比值中消去，仍影响正反密度和条件于观测的相位。置 \(u_*=\tfrac14[\log(p_+/p_-)+\log(q_+/q_-)]\)。因正反的半对数驱动比分别为 \(u_*\pm Q/2\)，有
\[
 L=\log(p/q)=a+2\operatorname{atanh}\{\tanh u_*\,\tanh(Q/2)\},
 \qquad |L-a|\le|\tanh u_*|\,|Q|.
\]
不等式来自 atanh 在正半轴凸。\(b=(p-q)/L=\int_0^1p^s q^{1-s}ds\) 在相等处连续延拓。由条件 Hölder，推到相机 Y 的 \(b\) 不大于边缘自身的对数平均。反序对合给
\(I_A\le\tfrac12\int b\,E_b[L\mid Y]^2\)。
这是原真律上的恒等与上界。下文直接在相机对数平均的**分子**保留正负号，避免把制备大偏差按两套正路径另计。数值不把混号全场当作 Gibbs。

## 2　末 16 次真实门的多项式

比较核为既有的 [H(.55)](../../goal03r4_next/memory_response/PROOF.md)。在原被动扩展 R 上，\(X=X_{48}\sim\pi\)，从该点起保留 16 次所有提议和门，包括拒绝提议。用 \(D=.016\|f\|^2\)，\(f_c=f\min(1,\sqrt{.55/D})\)，零场连续延拓。令
\[
 S=\sum_i\sqrt{h/2}\,f_c(X_i)\cdot\xi_i,\qquad
 \Gamma=\sum_i(D_i\wedge.55)/32\le T=.275 .
\]
沿[补钟](../../goal03r3/adjoint/power_window.md)把每次提议方向补成独立布朗小段，门在步末揭露，\(\Gamma\) 为停时，\(S=B_\Gamma\)。补至 T 后每个确定 t 的 \(B_t\sim N(0,t)\) 独立于 X，停时处不能作此假设。

H(.55) 的 48 步密度相对 \(\pi\) 为 \(w_e+x_e+\sigma(w_o+x_o)\)。\(w_e,w_o\) 是原 [T4 试探](../../goal03r3/weakdual/test.md)，\(w_e\) 含 1，x 是真实制备残差。写
\[
 M_t=e^{-t/2}\cosh B_t,\quad N_t=e^{-t/2}\sinh B_t,\qquad
 H_j(B_t,t)=[z^j]\exp(zB_t-tz^2/2).
\]
真实比较电影的混号密度是 \((w_e+x_e)M_\Gamma+(w_o+x_o)N_\Gamma\) 条件于 Y。对偶数 K 保留
\[
 U_K=w_e\sum_{0\le j\le K,\ j\text{ 偶}}H_j+
       w_o\sum_{1\le j<K,\ j\text{ 奇}}H_j .
\]
此处 \(H_j=H_j(S,\Gamma)\)，已除 \(j!\)。例如 \(U_2=w_e(1+(S^2-\Gamma)/2)+w_o S\)。没有改变接受率或把指数物理地替换成截断多项式。

令 \(A_t=N_t-\sum_{j<K,\ j\text{ 奇}}H_j\)，\(C_t=M_t-\sum_{j<K,\ j\text{ 偶}}H_j\)（均在 \(B_t,t\) 取值）。因 \(dH_j=H_{j-1}dB\)，试探高阶部分的余项二范平方为
\[
 \int_0^T E[1_{\Gamma>s}Z_s^2]ds,\qquad Z_s=w_e A_s+w_o C_s .
\]
这是全有限驱动的等式。确定 t 时的总方差上包
\[
 r(t)=m_e a(t)+m_o b(t),\quad
 a(t)=\sum_{j>K,\ j\text{ 偶}}t^j/j!,\quad b(t)=\sum_{j>K,\ j\text{ 奇}}t^j/j!,
\]
其中 \(m_e,m_o\) 分别上包 \(\pi w_e^2,\pi w_o^2\)。

## 3　有方向的钟费用

[clock.py](clock.py) 对 \(p=1,2,3\) 求 \(M_{2p}(t)\ge E Z_t^{2p}\)。因 \(A_t\) 奇、\(C_t\) 偶，只保留两者均为偶次幂的项。其比较高斯乘积是无自环的多重图之和，每个顶点度数分别在 \(K+1,K+3,\ldots\) 或 \(K,K+2,\ldots\)；边数 n 的系数为 n 个有序无向边满足度数条件的方案数除以 \(n!\)。因此系数非负，被 \(\binom{2p}{2}^n/n!\) 上包。主程序直接展开指数及截去的多项式，求至 54 阶，余项用全图正级数上端，[独立核验](audit.py)以每个顶点尚缺的最小度数为状态，接一边时将两端状态 j 各改成 \(|j-1|\)，重算所有保留系数。

每格 \([l,r]\) 以右端 \(M_{2p}(r)\) 和任意 \(y>0\) 得
\[
 E[1_{\Gamma>s}Z_s^2]\le M_{2p}(r)/(p y^{p-1})
                     +(1-1/p)y\,P(\Gamma>s).
\]
系数 \(\lambda=(1-1/p)y\) 逐格强制不下降，截距保持不变，故也适用于任一网格切点以后的尾段。函数 \(v\mapsto\int_0^v\lambda(s)ds\) 凸，沿 16 步平均用 Jensen 得 \(\int\lambda(s)P(\Gamma>s)ds\le\int\lambda(s)P_\pi(D/2>s)ds\)。于是只需[已有单场概率](../../goal03r4_next/memory_response/contrast.py)的左端上包，不用独立时间假设，也不对概率上包作差。结果记为 \(R(t)\ge\int_t^T E[1_{\Gamma>s} Z_s^2]ds\)。

**旧第五组事件。** [analytic.py](analytic.py) 用[既有径向多项式](../../goal03r4_next/tangent_source/PROOF.md)第 3 节控制 \(m_{n,j}=\pi w_e^{n-2j} w_o^{2j}\)。原 T4 的奇分数 u，方差参数 z，修正 d 满足
\[
 c=1-z/2,\quad
 w_e=1-z/2+z^2/8+d+cu^2/2+u^4/24,\quad w_o=cu+u^3/6 .
\]
至八次用[零模矩](../../goal03r3/orthogonal/powerloss/PROOF.md)，十至十八次以径向上包直接展开，再按 \(w_e^2\le1+1.04 w_o^2+D_0\) 倒推，\(D_0=(.00436\|X\|^2)^2+u^6/72+u^8/576\)。不调用新增静态样本。另列的 [checked.json](checked.json) 使用[已算 forcing](../../goal03r4_next/forcing/PROOF.md) 前九个受保护的静态矩。若相对第五组使用该备选，联合风险需额外计至多 \(9e^{-10}<.0004086\)，与已含这些列的事件合用时只计一次。

## 4　把制备与高次一起投影

设 \(d(V)=(E_R[V\mid Y]-E_R[V\mid Y]\circ\Theta)/2\)，\(d_H\) 是真实比较电影的同一反序投影。用[原时间谱式 (3)](../../goal03r4_next/memory_response/PROOF.md)的 odd 列，\(\lambda=.749518\)，\(A=(I-P^{16})/[2(1-\lambda)]\)，P 为被动可逆核。该证书实际控制
\[
 \langle x_e,A(I+\lambda A)^{-1}x_e\rangle
 +[(\cosh T-1)\|x_e\|^2+\sinh T\|x_o\|^2]/\lambda\le q^2,\quad q=.011101806 .
\]
在比较 \(d_H-d(U_K)\) 时，同一配对中的首项仍为 \(x_e\)，创新变成 \(x_e N_s+x_o M_s+Z_s\)。在 \([0,t]\) 整体平方去掉停时指示，确定时间三项的交叉可精确积分。前两项给原价格，Z 给 r(t)，交叉按确定时间的 Hermite 正交及 X 的 Cauchy 至多
\[
 2\sqrt\lambda\,q\sqrt{2m_e a(t)^2/T^2 + m_o b(t)^2/T}.
\]
用了 \(\cosh T-1\ge T^2/2,\ \sinh T\ge T\)。后段只对制备项平方去掉停时指示，Z 给 \(R(t)\)，交叉至多 \(2\sqrt\lambda q\sqrt{R(t)}\)。因此
\[
 \|d_H-d(U_K)\|_2^2\le q^2+
 \frac{r(t)+R(t)+2\sqrt\lambda q\,[\sqrt{2m_e a(t)^2/T^2+m_o b(t)^2/T}+\sqrt{R(t)}]}{\lambda}.
\]
这个配方的交叉没有用未停时的正交替代停时后的协方差。

## 5　标量乘积版本

取 \(\phi=\sqrt c\,u+u^3/(24\sqrt c)\)，或删去三次修正。令 \(U=(\phi(X)+S)^2/2-\Gamma/2\)，被动扩展倒放时接受边交换两端，拒绝提议保留原值。记 \(S'\) 为倒放得分，\(X'=X_{64}\)。直接代回给
\[
 \tfrac12(U-U^\Theta)=
 \tfrac14[\phi(X)+\phi(X')+S+S']\,
 \left[\delta(\phi+\tfrac h2 f_c\cdot G)+J_c\right]
 -\delta(D\wedge.55)/128 .
\]
\(J_c\) 使用同一 \(f_c\)。因为 \(P^{16}\succeq0\)，[原单场方差](../../research023/proof.md)及截幅收缩给最后一项二范至多 \(\sqrt{2\cdot4096\cdot2.413\,10^{-7}}/128\)。只在这一步使用被动 R 下的时间对合。

[square.py](square.py)将第 2 节的创新 Z 另加 \(V_s=(w_o-\phi)+(w_e-1)B_s\)。记 \(E_j,O_j\) 为 \(w_e-1,w_o-\phi\) 的 j 次绝对矩上端。线性与三次余系数异号，故 \(O_j\le.0079^j\pi u^j+d_3^j\pi u^{3j}\)，其中 \(d_3=1/8\) 或 \(1/6\)。用 \(\|d\|_2\le.001375\)，\(|d|\le.0063+.00436\|X\|^2\)，\(\|\|X\|^2\|_4\le4.168\,105^{1/4}\)（裸高斯线性矩支配与三角），对 \(w_e-1\) 的负常数和正多项式作平方并保留负的二次交叉，四次则取两者四次之和。确定 t 有 \(E V_t^2\le O_2+tE_2,\ E V_t^4\le O_4+6t\sqrt{E_4 O_4}+3t^2 E_4\)。第 3 节另算 V 的尾后与 Z 在尾段作二范三角。前段 V 与 Z 正交，r(t) 加 \(O_2t+E_2t^2/2\)，交叉中的 \(\sqrt{m_e}a,\sqrt{m_o}b\) 分别加 \(\sqrt{E_2}t^2/2,\sqrt{O_2}t\)。最后首项扣掉 \(\phi^2/2\) 后，除常数只剩 \(d-u^6/(1152c)\) 或 \(d+u^4/24\)。反序投影至多是其二范除 \(\sqrt2\)。这些价格均在同一 R 上。

## 6　可接入的量

对原电影相对被动的边缘密度 p、q 及 \(d=(p-q)/2\)，边缘对数平均给 \(I_A=2\int d^2/b_{\rm cam}\)。沿用[受限变分与时钟尾式 (5)](../../goal03r4_next/memory_response/CONTRAST.md)，令 \(B\ge\|d_H-d(U)\|_2\)，有
\[
 I_A\le 2e^{.094}(\|d(U)\|_2+B)^2+.00004552300 .
\]
这里最后一项已含真核转移、真实大对数部分与非线性，未将 b 随意换成被动律。在原第五组的条件下有下表。[时钟结果](analytic.json)与[乘积结果](square.json)的最后一列仅是将 A 原上端 .002343757453728 改进所需的充分预算，尚未证明投影满足该预算。

|保留的 U|仅展开尾二范|合计 B 上界|可付的投影二范|
|---|---:|---:|---:|
|\(U_2\)|.004375851|.014312089|.01803016|
|\(U_4\)|.000232548|.011163632|.02117862|
|\(U_6\)|.000013975|.011101924|.02124033|
|三次修正后仅留上式乘积|—|.020252255|.01209000|
|删三次修正后仅留乘积|—|.022269158|.01007309|

\(U_6\) 已几乎用尽旧制备误差允许的精度，继续增加同类 Hermite 阶数对这一接口收益很小。主要未定量仍是同一电影下的低阶有符号投影。上述界不含对连续时间极限的偏差评估，制备不能与主动稳态互换。未新增轨迹或接触确认数据。

在仓库根运行，四项默认只读核对。前两项为不依赖 forcing 的主分支，后两项为加上已有 forcing 事件的备选及独立系数复算。[screen.py](screen.py)仅作浮点诊断。
~~~powershell
python -B -X utf8 goal03_dynamic/density_mh_even/analytic.py
python -B -X utf8 goal03_dynamic/density_mh_even/square.py
python -B -X utf8 goal03_dynamic/density_mh_even/clock.py
python -B -X utf8 goal03_dynamic/density_mh_even/audit.py
~~~
