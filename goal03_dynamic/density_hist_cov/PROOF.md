# 用创新协方差控制历史信息

在原连续三维稳态开发盒，同一可见观测的历史增量费 A 至多 .022926，B 至多 .022448。联合当前可见流及[后验尾](../density_prefix_cut/PROOF.md)，五帧方向 KL 分别至多 .000999791、.001089477 nat。这里仍用整段无噪可见路径上包原相机。继承原密度界和连续稳态条件。本节无新轨迹或抽样，未验证启动、时间步及临界标度。

## 1　从倒放的初态预测到同一时刻的流

沿用[原滤波记号](../density_history_filter/PROOF.md)。正、反向可见附加漂移为 \(F_+=OD,\ F_-=O(D-2v)\)，可见过程满足
\(dY=(-QY+F_\pm)dt+\sqrt2\,dW^O\)。令 \(\pi B=E_\mu(B\mid Y)\)。在原稳态下，长度 t 的正向历史增量是
\[
 \mathcal E_+(t)=E_-\left|E_-[F_+(X_0)\mid\mathcal Y_t]-\pi F_+(X_0)\right|^2
\]
且 \(\mathcal Y_t=\sigma(Y_s:0\le s\le t)\)。这是把整段反向，原预测的末态变为初态。交换正反给 \(\mathcal E_-\)。由原条件创新及最小二乘，
\[
 4{\rm JS}_{\rm vis}/T\le\mu|\pi Ov|^2+(2T)^{-1}\int_0^T(\mathcal E_++\mathcal E_-)\,dt .
\]

固定倒放实验，令 \(U_0=U(X_0)\) 为任一平方可积初态向量，实际附加漂移为 \(\Phi_s\)，\(M_s=E[U_0\mid\mathcal Y_s]\)。则
\[
 E|M_t-M_0|^2=\tfrac12\int_0^t E\|\operatorname{Cov}(U_0,\Phi_s\mid\mathcal Y_s)\|_{\rm HS}^2 ds . \tag{1}
\]
证明取创新 Brownian
\(dI_s=(dY_s+QY_s ds-E[\Phi_s\mid\mathcal Y_s]ds)/\sqrt2\)。按原滤波证明第二节，固定初始可见数后的路径律和同初态可见 OU 律等价，有限维扩散的局部停止等价性及两端不爆炸即可。Brownian 表示性质在此等价换测度下保留，故 \(M-M_0\) 是对 I 的随机积分。用任一有界可预测矩阵 H 测试 \(E[U_0\cdot\int H\,dI]\)。真场噪声积分与初态正交，剩余漂移条件化即得积分核为上式条件协方差除 \(\sqrt2\)。漂移与 \(U_0\) 二范有限已足以作此测试，等距给 (1)。没有假定余速有四阶矩。

两处协方差都对已知的可见函数不变。沿用[一次控制](../density_history_center/PROOF.md)得到可见漂移的两个多项式代表 \(A_+,A_-\)，分别对应 \(OD,O(D-2U_{\rm flow})\)。按[Hodge 球](../density_multiplier_t/PROOF.md)，定义
\[
 T_r=v-U_{\rm flow},\quad \xi=\iota_{D-U_{\rm flow}}H,\quad Z=2T_r+\xi,\quad
 \mu|Z|^2=\mu|\xi|^2\le \tau^2=.006197239411333028 .
\]
这里 \(T=.016\) 是时间，\(T_r\) 是全场余速。两个实际代表为
\(A=A_+,\ L-R=A_-+O\xi-OZ\)，其中 \(L=A_-+O\xi,\ R=OZ\)。[三壳四阶范](../density_history_schmidt/checked.json)给 \(P\ge\|A\|_4^2,\ N\ge\|A_-\|_4^2\)。取 \(x_p\ge\|O\xi\|_p\)，故 \(\|L\|_4\le\sqrt N+x_4\)。

每个可见壳只取一对，壳维为 6、12、24。设 \(B^2=\tau^2/3,\ z=\|\pi R\|_2,\ d=\sqrt{B^2-z^2}\)，则 \(\|R-\pi R\|_2\le d\)。用[同刻显式流](../density_visible_sector/checked.json)的 \(S\ge\|\pi OU_{\rm flow}\|_2\) 得
\[
 \|\pi Ov\|_2\le S+(z+x_2)/2 .
\]
这一步是唯一的静态投影价格，未再加入旧余速费用。

## 2　余速只付二范

任意条件信息下，协方差的 HS 范平方至多两条件二矩之积。对其余期望用 Cauchy，再用条件 Jensen，得 (1) 中一对四阶输入的被积期望至多两输入四范平方的乘积。设 \(w=t/T,\ b=\sqrt{TP/4}(\sqrt N+x_4)\)。反向历史的预测目标为 \(L-R\)，观测漂移用 A。目标中 R 的嵌套投影是二范收缩，故
\[
 \sqrt{\mathcal E_-(t)}\le \sqrt{2w}\,b+d .\tag{2}
\]

正向历史目标 A，观测漂移 \(L-R\)。令 \(A_k\) 是 A 到半径 k 的欧氏球投影，\(u=\|A_k\|_4/\sqrt P\in[0,1]\)。此时余速在漂移端。由条件协方差的第二因子可去掉 \(\pi R\)，第一因子有界 k，故 \(E\|\operatorname{Cov}(A_k,R\mid\mathcal Y_s)\|_{\rm HS}^2\le k^2d^2\)。再对目标剩余作二范收缩，得到
\[
 \sqrt{\mathcal E_+(t)}
 \le \sqrt{2w}(bu+k\sqrt{T/4}\,d)+ \frac{P}{k}\sqrt{(1-u^4)/14.827} .\tag{3}
\]
最后一项由 \(|A_k|^4+14.827 k^2|A-A_k|^2\le|A|^4\) 得到。若 \(|A|/k=1+y>1\)，只需 \(4/y+6+4y+y^2\ge14.827\)，在 \(y_0=21/25\) 对 \(4/y\) 取切线再最小化二次式即证。截帽只用于估价，不改变波矢、记录或物理漂移。

[正式程序](joint_price.py) 在 \(\sqrt w\) 四个等分格上分别取 \(k=16,12,10,8\)。对 \(\sqrt w\in[l,r]\)，\((\sqrt{2w}f+g)^2\) 关于 w 的积分是
\[
 (r^4-l^4)f^2+\tfrac{4\sqrt2}3(r^3-l^3)fg+(r^2-l^2)g^2.
\]
每格把 u 分 2048 格，f 用右端、g 用左端，最后分别取最大。\(z^2\in[0,B^2]\) 分 512 格，当前项用右端，历史用左端，先加再取最大。[budget.py](budget.py) 是半径 9 及系数 14 的单格对照。均为非负量乘积，根号用整数平方核对，正式程序的定点层向上取整至 \(10^{-17}\)。[verify.py](verify.py) 用另一整数精度和未展开的时间平方重新逐格上包。

## 3　显式中心的矩

[center.py](center.py) 在三个代表上用[余速中心核](../density_phase_reverse/PROOF.md)的同一 \(D-U_{\rm flow}\)。固定输出的高斯二、四、八矩分别用逐词求和、四顶点图及[实部 Fock 矩阵](../density_phase_force/PROOF.md)。后两者与对应的原高斯矩上端取小。对 \(m_p\ge\gamma|\xi_k|^p\)，用
\[
 \mu|\xi_k|^p\le m_p+\sigma\sqrt{m_{2p}-m_p^2}
\]
时，p=2 取精确 \(m_p\)，p=4 核准 \(m_p^2(1+\sigma^2)\le m_{2p}\) 保证代入上端的单调性。这里 \(\sigma=.4251917227372341\)。对 \(|O\xi|^2\) 的二范按各有向分量求和，得 \(x_4=.092004392026627945208\)。

对 \(x_2\) 进一步用真实对称性把可见平方和换为 \(\sum_i (2/n_i)\sum_{k\in S_i}|\xi_k|^2\)，i 遍历三壳，\(n_i=|S_i|\)。[orbit.py](orbit.py) 取壳 i 一个有向代表 k，对另一壳的全部 l 算 \(\gamma\) 协方差。四个点按 \(k,-k,l,-l\)，删去第一对与第二对间无边的图，恰为扣掉乘积均值。各点分箱由代表的有符号轴置换得到。逐图在三种匹配中取最小收缩上包。每对壳的方差贡献为 \(4/n_j\) 乘对 l 的和。这样平方和在比较律下均值小于 .000273、方差小于 \(5.253\,10^{-7}\)。再用密度半径得到 \(x_2=.024105798142950172052\)。

## 4　结果和复算

[正式回执](joint.json) 的所有 KL 数字沿用原后验尾，逐一比较 \(T[(4{\rm JS}_{\rm vis}/T)/(1-a)+e_a]\)。[固定帽](checked.json) 是对照。

|量|A|B|
|---|---:|---:|
|历史单列|.022926|.022448|
|当前单列|.018771|.025172|
|共用余速后 \(4{\rm JS}_{\rm vis}/T\)|.037333|.042803|
|曲率 a|.025|.023|
|KL 上端，nat|.000999791|.001089477|

从仓库根分别在独立解释器运行，不重算历史大表。无抽样、轨迹或确认集读取。

~~~powershell
python -B -X utf8 goal03_dynamic/density_hist_cov/center.py
python -B -X utf8 goal03_dynamic/density_hist_cov/orbit.py
python -B -X utf8 goal03_dynamic/density_hist_cov/budget.py
python -B -X utf8 goal03_dynamic/density_hist_cov/joint_price.py
python -B -X utf8 goal03_dynamic/density_hist_cov/verify.py
~~~
