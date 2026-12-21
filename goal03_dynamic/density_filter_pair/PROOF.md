# 已知方向与未知方向的滤波抵消

**已知时间方向时能从一段记录推知的漂移变化，大部分也可能由不知道方向的观察者推知。** 对原连续三维稳态的可见路径，式 (1) 给出两种滤波协方差的精确差。对固定 OU 比较展开，A 在第一个非零历史项上只保留已知方向费用的 0.317%，B 保留 1.652%。这些百分比是插入系数，不是原驱动强度上的数值。A 中可以明确辨认 \(a+c+2d=0\) 的非共轭共振。包含相机噪声的五帧读出、启动与离散时间误差、临界指数均未由此确定。

## 1　完整真实过程的二次时间导数

\(Y=OX\) 表示原三对可见波矢，\(H_s=\sigma(Y_u:0\le u\le s)\)。在等先验混合下令方向标签 \(\epsilon=\pm1\)。正反漂移的可见部分写为 \(-QY+F_\epsilon\)，\(F_+=OD,\ F_-=O(D-2v)\)。\(J(T)={\rm JS}(P_+^{H_T},P_-^{H_T})\)。令
\[
 B=F_{-\epsilon}(X_0),\quad C_s=F_\epsilon(X_s),\quad
 p_\epsilon=P(\epsilon\mid H_s),\quad
 u_\epsilon=E[B\mid H_s,\epsilon],\quad w_\epsilon=E[C_s\mid H_s,\epsilon].
\]
用实坐标定义
\[
 K_\epsilon=\operatorname{Cov}(B,C_s\mid H_s,\epsilon),\qquad
 K=\operatorname{Cov}(B,C_s\mid H_s)
 =\sum p_\epsilon K_\epsilon+p_+p_-\,\Delta u\,\Delta w^\top .
\]
\(\Delta\) 为正方向减反方向。则
\[
 \boxed{\frac{4J(T)}{T}
 =\mu|\pi Ov|^2+\frac1{2T}\int_0^T(T-s)
 \,E\left[\sum_\epsilon p_\epsilon\|K_\epsilon\|_{\rm HS}^2-
                              \|K\|_{\rm HS}^2\right]ds ,}
 \qquad \pi=E_\mu[\cdot\mid Y].                              \tag{1}
\]
证明从[创新恒等式](../density_hist_cov/PROOF.md)出发。\(4J'(s)\) 在几乎处处是预测当前附加漂移时，给定和不给定方向的条件均值之差的二范平方。将长度 s 的可见路径倒放，同时交换方向标签，联合分布不变，当前目标成为 B。因此
\[
 4J'(s)=E|E[B\mid H_s,\epsilon]|^2-E|E[B\mid H_s]|^2 .
\]
两个条件均值是对同一初端变量的鞅。给定方向和混合两种创新等距分别产生 \(K_\epsilon/\sqrt2\) 和 \(K/\sqrt2\)。原创新证明对混合也成立，因为两个可见路径律都与同一可见 OU 参考等价。可见初态与方向独立，初端差为 \(\mu|\pi Ov|^2\)。再积分即 (1)。这一步要求同一可见历史，不能把两个相互独立提取的条件均值作差。纯可见的共同函数在两协方差中都消去，纯可见又依方向的函数则必须保留在 \(\Delta u,\Delta w\) 中。

更明确地，令 \(b=p_+p_-,\ U=\sum p_\epsilon K_\epsilon\)。被积差为
\[
 b\|K_+-K_-\|^2 - 2 b\langle U,\Delta u\,\Delta w^\top\rangle
                 - b^2|\Delta u|^2|\Delta w|^2 .
\]
它不必非负。翻转记录交换两类端点均值并交换标签，\(K_\epsilon\) 变为对向的转置。若不想引入混合测度下的平方，可以选择任意可见矩阵 \(D_s\)，把上述期望上包为
\(E[\sum p_\epsilon\|K_\epsilon-D_s\|^2-2b\langle D_s,\Delta u\,\Delta w^\top\rangle]\)。
当 \(D_s=K\) 取等。若 \(\|D_s\|_{\rm op}\le m\)，倒放和 Cauchy 给第二项上端 \(8mJ'(s)\)。因此用共同预测作扣除的关键在第一项。

在 \(s=0\) 写 \(A=O\nabla\log(d\mu/d\gamma)\)，\(C=Ov\)。真协方差的奇部分满足
\[
 \tfrac12(K_+-K_-)_{ij}
 =\operatorname{Cov}(A_i,C_j\mid Y)-\operatorname{Cov}(A_j,C_i\mid Y)
 =\partial_i\pi C_j-\partial_j\pi C_i-\pi(\partial_i C_j-\partial_j C_i).
\]
最后一步是可见条件密度求导，也可按可见测试函数分部理解。\(v-U_{\rm flow}\) 为梯度，故场旋度只涉及已知多项式流。零时公式概括了同刻对称力的消去，但跨时尚有新的反对称项，不能把零时公式直接外推。

## 2　固定比较 OU 的展开为何有确定系数

用同一比较高斯 \(\gamma=N(.824e_0,Q^{-1})\) 与 \(q_i=2.974+9|i|^2\)。引入 Duhamel 插入系数 \(0\le\lambda\le1\)，\(B_\lambda=-Q(X-.824 e_0)+\lambda D\)。\(\lambda=1\) 才是原真实驱动。下面仅计算 \(\lambda\downarrow0\) 的右侧系数。这个参数缩放整个剩余漂移，与只调节主动驱动或作近四维展开有别。

记 \(\mu_\lambda\) 为该生成元的稳态，\(R_\lambda=\nabla\log(d\mu_\lambda/d\gamma)\)，\(v_\lambda=\lambda D-R_\lambda\)。所有固定阶多项式矩对 \(\lambda\) 一致有界。确实，原物理漂移的 \(X\cdot B\) 中最高项是负的空间四次积分，主动三次项在有限维中可被它和常数吸收，所以物理漂移与 OU 漂移有共同的 \(X\cdot B\le C-c|X|^2\) 上界。线性插值保持该界，对径向幂用生成元即可。有限维加性非退化扩散有光滑正稳态密度。

还需要余速的高矩。用[隐藏场平移](../density_hist_shift/PROOF.md)第二节的末端分部，此处仅测试末态，方向 i 可取全场任意实坐标。取有限时长 L，隐藏平移改为 \(\eta(t)=(e^{q_i t}-e^{-q_i L})/(1-e^{-q_i L})\)，\(-L\le t\le0\)。它从零开始，故不需预设初态得分矩。用末态坐标的变常数式，令 L 趋无穷，得到
\[
 (R_\lambda)_i(X_0)=\lambda E\left[
 \int_{-\infty}^0 q_i e^{q_i t}D_i(X_t)\,dt+
 \frac1{\sqrt2}\int_{-\infty}^0 e^{q_i t}\partial_i D(X_t)\cdot dW_t
 \ \middle|\ X_0\right].
\]
平移与纯指数的差异在时间积分中为 \(O(L e^{-q_iL})\)，随机积分为 \(O(\sqrt L e^{-q_iL})\)，初态场项也趋零。按原截断分部并用矩界去截止，先对紧支末态测试得弱等式。随机积分矩不等式和一致多项式矩给任意固定 \(p\ge2\) 的 \(\|R_\lambda\|_{p,\mu_\lambda}=O(\lambda)\)。

沿用[二次 Hodge 分解](../density_hodge_second/PROOF.md)。令 \(U=U_{\rm flow}=\delta_\gamma H\)，\(S=D-U\)，这里 H 表示二形式，区别于带时间下标的滤过。写 \(\iota_S H=P+\delta_\gamma K_2\)，P 是梯度。\(T_\lambda=v_\lambda-\lambda U\) 为梯度，\(R_\lambda=\lambda S-T_\lambda\)。再令 \(G=T_\lambda+\lambda^2P\)。平稳分部使 G 与 \(v_\lambda\) 正交，也与 \(\delta_{\mu_\lambda}H,\delta_{\mu_\lambda}K_2\) 正交。所需截断可用有界截断的势乘空间截断，再在梯度二范中取极限。按照 \(\delta_{\mu_\lambda}H=U-\iota_{R_\lambda}H\)，利用同一反对称核的自收缩为零，得到
\[
 \|G\|_2^2
 =\mu_\lambda G\cdot(\lambda^2P-\lambda U)
 =-\lambda^3\mu_\lambda G\cdot
       (\iota_{S+\lambda P}K_2+\iota_P H).
\]
因此 \(v_\lambda=\lambda U-\lambda^2P+O_{L^2}(\lambda^3)\)。结合上一段的高矩，插值得 \(v_\lambda/\lambda-U\to0\) 于任意固定有限阶的 \(\mu_\lambda\) 范。

高斯对数 Sobolev 与得分二矩给 \(D_{\rm KL}(\mu_\lambda\Vert\gamma)=O(\lambda^2)\)。在固定时段，路径相对 OU 的熵还加 \(\lambda^2 T\mu_\lambda|D|^2/4\)，由局部等价与可积漂移得到。故正向路径依全变差收敛到平稳 OU，反向和等权混合也如此。条件均值的使用并不需滤波稳定性假设。对任一有界函数 u，在共同可见信息下两套条件均值之差的 \(L^1\) 至多 \(4\|u\|_\infty\) 乘两路径律的全变差距离。可将其符号作为可见测试直接证明。用一致高矩截断并插值，可将所需条件一、二矩分别在四范、二范下比较。由此 \(K_\epsilon/\lambda^2\) 和 \(K/\lambda^2\) 的平方期望均收敛到对应比较 OU 值。时间积分可用一致四矩支配。已知方向时用带标签概率，混合时用同一联合分布省略标签。两种情况下均无需对稀有可见历史作分母下界。

## 3　双时刻的符号和共振

把 \(A_+=OD,\ A_-=O(D-2U)\) 代入 OU 律。用 \(J_0=\pi_\gamma OU\) 表示显式可见三角流。此节定义的 \(K_\epsilon^0\) 为 \(A_{-\epsilon}(0),A_\epsilon(s)\) 给定可见历史的协方差。隐藏 OU 和可见 OU 独立，标签此时也独立。因此
\[
 B_0=(K_+^0+K_-^0)/2,\quad D_0=(K_+^0-K_-^0)/2,\quad
 L_0=J_0(Y_0)J_0(Y_s)^\top,\quad K^0=B_0-L_0 .
\]
混合项的负号来自初端取反方向。故 (1) 中历史部分除以 \(\lambda^4\) 的极限为
\[
 h=\frac1{2T}\int_0^T(T-s) E_{\rm OU}
     [\|D_0\|^2+2\langle B_0,L_0\rangle-\|L_0\|^2]\,ds .             \tag{3}
\]
下表取 \(T=.016\)，数值均乘 \(10^6\)，保留原 4JS 率的归一。

|相机|已知方向|混合方向|奇部分平方|交叉项|三角平方|净 h|
|---|---:|---:|---:|---:|---:|---:|
|A|65.2194543|65.0127614|.2066929|0|0|.2066929|
|B|71.2800193|70.1028994|.4553627|.9417150|.2199578|1.1771199|

A 的 \(J_0=0\)。对 \(a=(1,0,0),d=(-1,-1,0),c=(1,2,0)\)，按双线性复坐标写出的 \(D_0\) 有[以下精确词](selection.json)。三个系数按下式顺序均为正。
\[
 (D_0)_{a,c}\simeq .01876426 e^{-38.974s}Y_c(0)Y_a(s)
 +.03572426 e^{-11.974s}Y_{-d}(0)Y_{-d}(s)
 +.00397513 e^{-2.974s}Y_a(0)Y_c(s).
\]
中间项来自 \(a+c+2d=0\)。同一共振还给出
\[
 (D_0)_{d,d}=\frac{635711870496}{15113757770075}e^{-11.974s}
   [Y_{-c}(0)Y_{-a}(s)-Y_{-a}(0)Y_{-c}(s)].
\]
它同刻消失但在正时距有贡献。相反，\(a,a\) 与 \(c,c\) 在这一阶的所有时间上都为零。复坐标同时包括共轭，HS 费用为全部有向输出对的模平方和。

[计算](pair.py) 逐个有向输出把漂移 Wick 词分为可见与隐藏子词。两时刻协方差只保留互为反号且非空的隐藏子词 I，贡献
\(e^{-s\sum_{i\in I}q_i}\prod_j n_j!/\prod_{i\in I}q_i\)，其中 \(n_j\) 为 I 内占数。可见词先在各自的时刻 Wick 相乘，再在两个时刻配对。总速率 w 的时间系数为
\(T\sum_{j\ge0}(-wT)^j/[2(j+2)!]\)。取第 75、76 阶上下端，逐项检查 \(0\le wT\le12\)，按正负区分舍入方向。[独立计算](verify.py) 用点积生成有序漂移项，直接在四个顶点配对全部可见槽，改从时间另一端展开正项级数。两个方向、混合、奇部分与净值均在[回执](checked.json)的 \(10^{-21}\) 区间内。

## 4　领先的同刻项及总率

令 \(M\) 为 \(OU-J_0\) 的隐藏高斯负散度原像。固定可见输出 k 和隐藏输入 i，记 \(j=k-i\)，U 的有序二次系数为 u。取 \(M_{k,i}=(1+1_{j\in O})u Y_j/q_i\) 乘产生动量 i 的方向。直接核对 \(\delta_{\gamma,H}M=OU-J_0\)，H 在此下标表示隐藏坐标。利用[隐藏分部](../density_hidden_stein/REPORT.md)，
\[
 \pi_\lambda OU=J_0+\pi_\lambda M R_\lambda,\qquad
 \pi_\lambda Ov_\lambda
 =\lambda J_0+\lambda^2\pi_\lambda(MS-OP)+o_{L^2}(\lambda^2).
\]
这里 \(R_\lambda/\lambda\to S\) 于四范，故乘 M 后收敛于二范。A 的 \(J_0=0\)，所以 \(\pi_\gamma(MS-OP)\) 对高斯可见梯度正交，直接由平稳流的正交性除以 \(\lambda^2\) 再取极限。又 P 是梯度，独立高斯隐藏积分保持可见梯度。因此 A 的系数恰是 \(\pi_\gamma MS\) 去掉其可见高斯梯度投影。B 的第一项就是非零 \(J_0\)。

按[静态回执](current.json)，A 恰有 18 个非零有向三阶词，给同刻系数 \(0.9928820939032\,10^{-6}\)。B 恰有 6 个非零有向二阶词。因此
\[
 \frac{4\,{\rm JS}_{A,{\rm vis}}}{T}
   =c_A\lambda^4+o(\lambda^4),\quad
 c_A\in[.000001199574990852538,.000001199574990852540],
\]
\[
 \frac{4\,{\rm JS}_{B,{\rm vis}}}{T}
   =c_B\lambda^2+o(\lambda^2),\quad
 c_B\in[.004917767290379864404,.004917767290379864405].
\]
B 的 (3) 只是该阶历史，未计算同阶静态修正。[程序](current.py)还用两隐藏腿时按速率分配的另一原像检验了投影不变性。[独立核对](current_check.py)构造 \(\nabla h_1=S\) 的一阶势，转而计算 \(\pi_\gamma(OU h_1)\) 并去梯度。此式在 A 由 \(J_0=0\) 及高斯隐藏分部等于前述方法，24 个系数全为有理数相等。

## 5　证据边界与复算

式 (1) 对 \(\lambda=1\) 也严格，但本次没有把未知的高次历史与静态余项控制到可以沿用表中抵消比的程度。尤其不能将比较 OU 的方向预测当成真实相机 KL。这里对原相机可见子空间的无噪连续观测作率分析，未读取开发轨迹或确认集。未获得 Gate D 重开结论。

在仓库根运行，默认只读。

~~~powershell
python -B -X utf8 goal03_dynamic/density_filter_pair/pair.py
python -B -X utf8 goal03_dynamic/density_filter_pair/verify.py
python -B -X utf8 goal03_dynamic/density_filter_pair/selection.py
python -B -X utf8 goal03_dynamic/density_filter_pair/current.py
python -B -X utf8 goal03_dynamic/density_filter_pair/current_check.py
~~~
