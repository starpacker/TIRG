# 用真实得分的 Bochner 恒等式限制平稳流

沿[上游二次流](../hodge/flow.py)的同一三维连续主动稳态，取 \(K_i=9|i|^2,\ q_i=K_i+2.974,\ \beta=.824\)，协方差 \(Q^{-1}\) 的比较高斯中心为 \(\beta e_0\)。所有模式遍历 123 个指标，含正负模，空间平均归一。记 \(v=B-\nabla\log\mu,\ V=\mu\|v\|^2\)。这是全场流速的界，不向相机 KL 或临界指数外推。

## 恒等式

在实正交坐标取二形式范数为反对称矩阵 Frobenius 平方范数的一半再开方。定义 \(H\) 为 \(dB\) 每个三模系数除以 \(q_i+q_j+q_k\) 后的线性二形式。三角形中分母全对称，分子循环和为零，故 \(dH=0\)。零模场方向的线性系数为零。令 \(\delta_\mu\) 与 \(\delta_0\) 分别为 \(\mu,\gamma\) 下 d 的伴随。高斯二形式拉普拉斯在这些线性系数上乘三频率和。于是 \(U=\delta_0 H\) 满足 \(dU=dB\)。在整个实向量空间 \(U-B\) 为梯度，稳态流与梯度正交，故
\[
 \mu(v\cdot U)=V,\qquad \mu\|v-U\|^2=\mu\|U\|^2-V.
\]
这里用[159 的正则性和无穷远控制](../../research159/proof.md)。多项式与含真实得分的积分分部可用球形截断再取极限，所需场、得分及一阶得分导数乘积由同一矩界控制。

置 \(A=HH^*,\ S=\mathrm{sym}\,\partial v,\ C=dB\)。以分量记 \(\partial_i^*=-\partial_i-\partial_i\log\mu\)。展开 \(d\delta_\mu+\delta_\mu d\)，对角得到 \(\sum_i\partial_i^*\partial_i\)，每条外腿各有交换子 \([\partial_i,\partial_j^*]=-\partial_{ij}\log\mu\)。内积中两条外腿抵消二形式范数的 \(1/2\)。因 \(dH=0\)，
\[
 L:=\mu\|\delta_\mu H\|^2
 =\|\nabla H\|_{\rm form}^2
 +\mu\,\mathrm{tr}\big[A(-\mathrm{sym}\,\partial B+S)\big],
 \qquad c:=\mu\langle C,H\rangle=\mu(v\cdot\delta_\mu H).
\]
实场空间分部给 \(-\mathrm{sym}\,\partial B=Q+\Pi(X^2/2-.02KX-1.974)\Pi\)，括号表示乘法。用复 Fourier 坐标写
\[
 M_{o,k}=\frac{K_{k-o}-K_o}{25(q_{k-o}+q_o+q_k)},\
 b_k=\sum_o M_{o,k}^2,\quad
 c_k=\sum_o M_{o,k}^2(q_o+q_k/2),\quad
 d_k=\sum_o M_{o,k}^2(q_{k-o}+q_o+q_k)^2.
\]
球外系数全零。矩阵的 o 行、\(o-k\) 列为 \(M_{o,k}X_k\)，整体符号取决于二形式矩阵约定，所有矩阵平方取相同值。由交换 \(o\leftrightarrow k-o\) 得 \(c=\sum c_k p_k\)，其中 \(p_k=\mu|X_k|^2\)，矩阵范数 \(\mu\|C\|_F^2=\sum d_kp_k\)。列按空间求绝对值平方之和给
\[
 a_X=\sum_o\Big|\sum_k M_{o,k}X_k e^{ik\cdot x}\Big|^2,\qquad
 P_e=\int a_X(X^2/2-.02KX-1.974).
\]
于是
\[
 L=c+\delta+\mu P_e+\mu\operatorname{tr}(AS),\qquad
 \delta=\tfrac12\sum_k b_k(1-q_kp_k).
\]
其中常数 \(\sum b_k/2\) 来自 \(\nabla H\)。由 \(V\ge 2c-L\) 得独立下界。另令
\[
 P=\|U\|^2-\sum_k c_k|X_k|^2+
 \tfrac12\sum_k b_k(1-q_k|X_k|^2)+P_e.
\]
则 \(\mu\|v-U\|^2\le \mu P+\mu\operatorname{tr}(AS)\)，在同一多项式内保留消去。

## 对称导数与功率

由[流分部](../edge2/PROOF.md)取 \(p=2\) 得
\(\mu\|S\|_F^2=\mu\|C\|_F^2/4+\mu\,v^\top(\partial B)v\)。
在 \(\langle X,KX\rangle\le470\) 上用 \(1-.03058\sqrt{470}>.0004\cdot470\) 可丢最后项。其余按[200](../../research200/proof.md)同一尾界至多付 .008。由[二阶位移](../t228/PROOF.md)与高斯 Cauchy，
\[
 \sum_k d_k p_k\le\sum d_k/q_k+
 2\sqrt{.086788\sum(d_k/q_k)^2}+.086788\max(d_k/q_k),
\]
零模权为零。对 \(\mu\|A\|_F^2=\mu\|H\|_{S_4}^4\) 取 Schatten 四范及概率四范三角。高斯部分利用实反对称性展开 \(\operatorname{tr}H^4\)，相邻配对给 \(2\sum_o(\sum_k M_{o,k}^2/q_k)^2\)，交叉配对按四步 \(i,j,-i,-j\) 在闭路上相乘并除 \(q_iq_j\)。位移 \(W=X-Z\) 部分因奇异值成对，四次和不超过二次和平方的一半，即至多
\[
 \tfrac12\max b_k\,\max_{k\ne0}(b_k/K_k)\,E[\|W\|^2\langle W,KW\rangle].
\]
最后一个矩采用[共同梯度矩](../weighted/PROOF.md)。将上述两种矩阵平方范上端相乘开方得到 corr。

由[功率得分](../../goal03r7/THEORY.md)、[总功率](../../goal03r14/THEORY.md)及[流上端](../hodge/flow.json)，
\[
 p_i\ge t_i^{-1}-V_i/(4t_i^2),\qquad
 t_i=1+K_i+4.313/2,\quad \sum V_i=V\le1.260486.
\]
因此分别对 \(c_i,\ c_i+q_i b_i/2\) 付最坏一壳的价格，得 \(c\ge c_*,\ c-\delta\ge z_*\)。置 \(r=z_*-\mathrm{upper}(\mu P_e)-\mathrm{corr}\)。由于 \(L\le2c-r\) 且 \(c\ge c_*>r>0\)，Cauchy 还给
\(V\ge c^2/(2c-r)\ge c_*^2/(2c_*-r)\)。

## 真实静态项和误差

记 \(L_{ij}=\sum_o M_{o,i}M_{-o,j}\)，
\(a=\sum b_i/q_i,\ p=(\beta^2+\sum 1/q_i)/2-1.974\)。
对比较场减去中心做 Wick 展开。下表为零总动量的逐**有序**元组系数，多重腿保留标号。可由二次的 \(a_X\) 和至多二次的括号直接收缩，注意 \(M_{o,0}=0\)。

|次数|系数|
|---|---|
|0|\(ap+\sum_{ij}L_{ij}/(q_iq_j)\)|
|1|\(\beta a\)|
|2|\(p b_i+a/2+2\sum_j L_{ij}/q_j\)|
|3|\(\sum_{\rm cyclic}(\beta-.02K_i)L_{jk}/3\)|
|4|\(\sum_{i<j\ {\rm slots}}L_{ij}/12\)|

合并多项式 P 时其余常数恰好消去，二次项再减 \(c_i+q_i b_i/2\)，另加[二次流平方](../hodge/flow.py)的非常数 Wick 系数。对两组分别先按有符号轴置换的轨道累加，缩放 \(10^{-6}\) 并按 \(10^{-24}\) 外包。位移一阶严格沿[联合生成元](../mixed/PROOF.md)对完整梯度估价。其余沿[混合四迹](../triangle2/CROSS.md)，对四次项余下两条或一条高斯腿的结果记 2、3，对纯位移二、四次块记 -2、-4。三次项另外使用同一四迹的 \((j,m)=(2,1)\) 与纯位移 \(j=3\) 的一腿、两腿分块。后者取每块 Hilbert–Schmidt 范数最大值乘 \(\sqrt{R_2R_4}\)。全程用至多四阶的联合位移矩和一阶迁移所需的六阶尾部，二阶场半径取[.247 上端](../zero_static/PROOF.md)。

在仓库根运行 python -B goal03_dynamic/hodge_flow/bound.py，核对 [checked.json](checked.json)。所有不等式保留上游条件风险和旧表数值误差假设，不生成新样本。此处为连续稳态，未作时间离散或初态近似，亦未支付从原制备律及离散更新转入此稳态的误差。有限球就是原物理模型，静态四次式为精确恒等式，未截断真实动力学。V 的下界并不直接给所观测方向信息的下界。
