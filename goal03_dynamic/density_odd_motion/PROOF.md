# 两方向真实半群的同刻抵消和端点后验

固定三维连续主动稳态和 \(h=.004\) 时，A 三复模两段显式漂移的联合二范不超过
**.007391954542175169989**。按方向分开后直接三角为 .019638682391376611942。后验只用于估计同一函数在正反两个真实半群中的差。全场后验没有加入相机数据。

## 1　所控制的项

沿用[两种显式漂移的定义](../density_odd_force/PROOF.md)，取 \(k=a,d,c\) 对应 \(K=9,18,45\)，\(q_k=K+2.974\)。记 \(P^\pm_u\) 为真实正反半群。本文控制
\[
 B_k=\frac1{2h}\int_{u,w\ge0,\ u+w\le h}
 e^{-q_k(h-u-w)}
 [P_u^+A_+(k,w)-P_u^-A_-(k,w)]\,du\,dw .
\]
实正交总价是 \((2\sum_k\|B_k\|_{2,\mu}^2)^{1/2}\)。若还对单帧观测取条件均值，二范不增。这里只计这一个传播项。真实反向力中显式 \(G_-=D-2U\) 之外的余速项另计，\(P_u^-\) 本身保留真实动力学。

设 \(A_\Delta=A_+-A_-\)。在被积函数内可写为
\[
 P^-_u A_\Delta+(P^+_u-P^-_u)A_+
 \quad\text{或}\quad P^+_u A_\Delta+(P^+_u-P^-_u)A_- .
\]
第一项用平稳 Markov 收缩和同一场的差值二范。第二项的测试函数 f 可在 \(A_+\) 和 \(A_-\) 中逐格选用。

## 2　条件方向信息

令正反全场路径以等先验混合，\(x\) 为时长 u 的路径方向符号后验均值。给定初态，先验仍各半。对任意复测试 f 由条件 Jensen 得
\[
 \|(P^+_u-P^-_u)f\|_2^2
 \le 4E[x^2 |f(X_u)|^2]=4\mu[|f|^2 M],\qquad
 M(X_u)=E[x^2\mid X_u].
\]
写 \(\bar P_u=\frac1{2u}\int_0^u(P^+_s+P^-_s)\,ds\)。由[终点条件下的全场方向 KL](../density_prefix_joint/PROOF.md)有
\(E[2x\,\operatorname{atanh}x\mid X_u]\le u\bar P_u |v|^2\)。
这是把终点条件路径倒放再按起点应用 Girsanov 的两方向均值，扩散实协方差为 2，漂移差为 \(2v\)。原能量可积和停时极限仍适用。因 \(\psi(m)=\sqrt m\,\operatorname{atanh}\sqrt m=\sum_{j\ge0}m^{j+1}/(2j+1)\) 凸，条件 Jensen 给
\[
 \psi(M)\le (u/2)\bar P_u |v|^2\le(\sqrt A+\sqrt B)^2,\qquad
 A=(u/2)\bar P_u|U-P|^2,\quad B=(u/2)\bar P_u|Z|^2.
\]
这里 \(v=U-P+Z\)，P 是[显式第二次校正](../density_hodge_second/checked.json)，\(Z=v-U+P\) 的[二范上端](../density_hodge_product/checked.json)为 .015918660718898639245。M 和 A、B 是状态函数。u=0 时半群差取零。

对 \(c\ge1\) 有标量不等式
\[
 M\le c A+L_c\sqrt B,\qquad
 L_c=\sup_{0<m<1}\frac{2m}{\sqrt{\psi(m)}+\sqrt{\psi(m)-m/c}} .
\]
若 \(m=M>cA\)，以 \(a=\sqrt{\psi(m)},z=\sqrt A\) 记号，\(\sqrt B\ge a-z>0\)。函数 \((m-cz^2)/(a-z)\) 在 \(0\le z\le\sqrt{m/c}\) 上最大值取在 \(z=a-\sqrt{a^2-m/c}\)，代入即得。其余情形直接成立。[程序](bound.py) 用 \(m\in[j,j+1]/512\) 的右端控制分子中的 m，分母先提出 \(\sqrt m\) 再用左端的 28 项级数控制 \(\psi(m)/m\)。平方根向下舍入后给出全区间上包。式中同时成立的 10 个 c 逐格择小。

## 3　仅用余速二范

令 \(a_2,a_4\) 为 f 的二、四范上端，\(m_0=\gamma|U|^2\)，\(W=|U|^2-m_0\)。原[二矩](../density_prefix/tail.json)和[三矩](../density_prefix_joint/moments.json)给
\[
 m_0\le1.054841076764200501,\quad
 \mu W^2\le d_2=.329552169573306159,\quad
 \mu|W|^3\le d_3=1.026589397308764633 .
\]
对 \(b>0\) 有 \((W-b)_+^2\le4|W|^3/(27b)\)，只需在 \(W=3b\) 核对比值最大值。由平稳性、二范收缩与 Cauchy，
\[
 \mu[|f|^2\bar P_u |U|^2]\le
 V_f=\min\left(m_0a_2^2+\sqrt{d_2}\,a_4^2,\
 \min_b[(m_0+b)a_2^2+\sqrt{4d_3/(27b)}\,a_4^2]\right)
\]
其中 b 从 .1 至 9.9 每 .1 取一项。由带权二范三角和 \(\bar P_u\) 保持 \(\mu\)，
\[
 \mu[|f|^2 A]\le uD_f,\qquad
 D_f=(\sqrt{V_f}+\|P\|_4 a_4)^2/2,\qquad
 \mu[|f|^2\sqrt B]\le\sqrt u\,G_f,\quad G_f=\|Z\|_2 a_4^2/\sqrt2 .
\]
合得 \(\|(P^+_u-P^-_u)f\|_2\le2\sqrt{cuD_f+L_c\sqrt u\,G_f}\)。P 的四范上端 .146926121506066584017 来自上述第二次校正的 P 行。没有对 Z 使用四阶矩，也不要求路径方向后验与端点力独立。

## 4　解析积分和联合费用

在第 i 格中 \(w\in[i,i+1]h/8\)，写 \(l=(7-i)h/8,\ r=(8-i)h/8\)。积分域变成 \(l\le y=h-w\le r,\ 0\le u\le y\)。定义
\[
 E_p=\left[\frac{p y-1+e^{-p y}}{p^2}\right]_l^r,\qquad
 r_1=(r^3-l^3)/6,\qquad r_2=4(r^{5/2}-l^{5/2})/15 .
\]
它们分别是区域上 \(e^{-p(y-u)},u,\sqrt u\) 的积分。以 \(a_\Delta\) 表示同刻差二范上端，积分 Cauchy 给单格贡献上端
\[
 \frac1{2h}\left(a_\Delta E_{q_k}
    +2\sqrt{E_{2q_k}(c r_1D_f+L_c r_2G_f)}\right).
\]
另与 \(E_{q_k}(\|A_+\|_2+\|A_-\|_2)/(2h)\) 取小。各格先按同一复模三角，再联合正负模平方。指数按 19、20 阶交错界和整数开方上下包围，配合分数运算和向上取整。[回执](checked.json)中的 same 和 switch 分别为差值及半群变化的费用。

|壳 K|同刻差|半群变化|总费|
|---|---:|---:|---:|
|9|.002727169|.001366386|.004093554|
|18|.001683279|.001186567|.002869845|
|45|.000672353|.000853199|.001525551|
|三壳实场|.004630969|.002829451|.007391955|

从根目录运行 python -B -X utf8 goal03_dynamic/density_odd_motion/bound.py。原八格力矩和密度、余速证书条件不变。没有新增采样、物理轨迹或确认集读取。该项不单独判定完整速度、方向 KL、仿真初态、时间步误差或三维临界标度。
