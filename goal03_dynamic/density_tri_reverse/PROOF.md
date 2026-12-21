# B 三腿的最后一次真实传播

在原三维连续稳态、原帧距和原 B 读出权下，末次真实半群双积分对 \(10^6\mu O/h\) 的绝对费用至多 **5.813693**。这里只给传播余项，均值还需同刻源。

## 连接原读数

依次取 \((1,0,0),(1,1,0),(-2,-1,0)\)，\(K_i=9,18,45\)，\(q_i=K_i+2.974\)。每次选一根 i，另外两根记 j,l。\(f=X_i,\ g=X_jX_l\)。[传递恒等式](../density_phase_time/PROOF.md) 的两个速率为 \(\alpha=q_i,\ \beta=q_j+q_l\)，核 \(K(t)=(e^{-\alpha t}-e^{-\beta t})/(\beta-\alpha)\)。[原相机权](../../goal03r3/cold/AUDIT.md) 仍用
\[
 w=(-.115,-.195,-.92),\quad u_i=K_i+3,\quad v_i=81-u_i,\quad
 I_i(h)=\frac{e^{-u_i h}-e^{-v_i h}}{v_i-u_i}.
\]
故在 \(10^6\mu O/h\) 单位下每个双积分乘 \(10^6|w_i|/I_i(h)\)，不除以传递核。两个速率的次序在第三支倒转，两差商仍为正。

## 同一余速二矩

设 \(D=B+Q(X-.824e_0)\)，\(F=D_i,\ G=X_lD_j+X_jD_l\)。记 \(F_0,G_0\) 为将 D 换成 \(D-2U\) 的结果，\(T=v-U\) 是梯度余速。于是 \(F^-=F_0-2T_i,\ G^-=G_0-2X_lT_j-2X_jT_l\)。由[定向四顶点法](../density_phase_reverse/PROOF.md)逐支给两个显式项的高斯二矩 m 和四矩上端 b，再用 \(\sqrt{m+\sigma\sqrt{b-m^2}}\) 给真实二范。这里 \(\sigma=.4251917227372341\)。

[正向分格](../density_tri_force/)每格给 \(A=D\cdot\nabla R_sF\) 的真实二、四范 \(A_2,A_4\) 上端以及 \(B'=D\cdot\nabla R_sG\) 的真实二范 \(B_2\) 上端，R 为比较 OU。对任意 \(t\ge0\)，真实半群 \(P_t\) 保持平稳概率且收缩上述范数。取三壳实维数 \(n_i=6,12,24\)，由各壳对称与[余速球](../density_prefix/tail.json)有 \(\sum n_i\mu|T_i|^2\le\tau^2=.006197239411333028\)。故
\[
 |\mu(G^-P_t A-F^-P_t B')|
 \le \|G_0\|_2 A_2+\|F_0\|_2 B_2+
 2\tau\sqrt{B_2^2/n_i+\mu W |P_t A|^2},
 \quad W=|X_l|^2/n_j+|X_j|^2/n_l.
\]
这同时计入两条可分辨的伴随腿。令 \(p=\max\{1/(n_jq_l),1/(n_l q_j)\}\)。在比较高斯下，W 至多为 p 乘两个独立单位指数的和。因此对 \(b=pr\)，
\[
 m_d=\gamma (W-b)_+^d\le p^d e^{-r}(d+1+r)d!,\quad
 \mu W |P_t A|^2\le bA_2^2+A_4^2\sqrt{m_2+\sigma\sqrt{m_4}} .
\]
每格尝试 \(r=0,\ldots,23\) 取最小上端，指数上端为正部分和倒数。此处只用 T 二阶矩，未假定跨时独立。

对正向 s 格 \([x,y]\) 乘权 \(J(h-x)-J(h-y)\)，\(J(t)=\int_0^t(t-z)K(z)\,dz\)。对各支分别取范后相加。

|壳|显式 F|显式 G|余速|总计|
|---|---:|---:|---:|---:|
|9|.290667|.162797|.056279|.509742|
|18|.507173|.313152|.101222|.921546|
|45|2.110375|1.737775|.534257|4.382406|

总量依未舍入分项计算。[verify.py](verify.py) 另用有符号整数 Wick 乘积核对六个四矩都在图上端内，逐词对照前向核，且直接用未交换顺序的两速率作幂级数求积，核对 24 格和三个原相机差商。独立小核验未用于缩减上表。默认比对[回执](checked.json)，不新增样本、轨迹或风险。

~~~powershell
python -B -X utf8 goal03_dynamic/density_tri_reverse/main.py
python -B -X utf8 goal03_dynamic/density_tri_reverse/verify.py
~~~
