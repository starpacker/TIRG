# 再分解一次稳态梯度余速

原三维连续稳态上的余速可以先移去一个显式梯度 P，再用更小的二范球表示其余部分。这个做法只对显式场计算高阶矩，没有假设真实得分近似高斯。按完整 123 个实坐标计向量范，矩阵均为全 Frobenius 范，包含两种指标次序。以下数值向上显示，精确回执为 [checked.json](checked.json) 和 [first.json](first.json)。

|量|比较律二矩|真实律二范|真实律四范|
|---|---:|---:|---:|
|P|.001561398|.057679|.146927|
|K|.000019629|.005793|.011433|
|C|4.271574|2.590817|5.377197|
|H|.017378792|.136616|.137555|

另有 \(\|\|H\|_{\rm op}\|_{4,\mu}\le .051181757\)。这些只是在固定盒连续稳态约束下的辅助界，沿用密度证书的条件，未改变观测、采样或驱动。

## 1　第二个梯度与二形式

沿用[原二形式](../hodge_force/PROOF.md)与[余速正交性](../density_multiplier_t/PROOF.md)。设 \(D=B+Q(X-.824e_0),\ v=B-\nabla\log\mu,\ U=\delta_\gamma H,\ C=D-U,\ T=v-U,\ \xi=\iota_C H\)。C 和 T 都是梯度。按 \(q_i=2.974+9|i|^2\) 的高斯律把 \(\xi\) 分成
\[
 \xi=P+\delta_\gamma K,\qquad
 P=\nabla(-L_0)^{-1}\delta_\gamma \xi,\quad
 K=(d\delta_\gamma+\delta_\gamma d)^{-1}d\xi .
\]
\(L_0\) 是 OU 生成元。二形式按有序反对称核表示，内积才用 Frobenius 内积的一半。此处 K 表示二形式，色散写为 \(9|i|^2\)。

[forms.py](forms.py) 用未白化有序 Wick 核。令 W 是含微分槽的完整动量词，总动量为零，\(|W|=d+1\)。置
\[
 A_z=\xi_{-z}(W\setminus z),\quad \Lambda=\sum_{z\in W}q_z,\quad
 p=\frac{\sum_{z\in W}q_z A_z}{\Lambda}.
\]
一个微分槽 z 对应向量输出 \(-z\)。两个槽 \(a,z\) 对应 K 的输入 a、输出 \(-z\)。逐槽算子是
\[
 P_{-z}(W\setminus z)=p,\qquad
 K_{a,z}(W\setminus\{a,z\})=\frac d\Lambda(A_z-A_a).
\]
由 \(d\xi\) 对输入导数贡献 d，再除含微分槽的总速率得第二式。对 K 取 \(\delta_\gamma\) 后，余下 d 个输入轮作 a，每个带 \(q_a/d\)，总和即 \(A_z-p\)。第一式各槽一致，故为梯度。d 为零时无 K，重复腿仍按位置求和。代码 API 为 P(k,legs)、K(a,k,legs)，后者的 k 是输出而非第二个下指标。hd.kernel 的原三次空卷积产生 0.0，先归为分数零，再逐槽断言为有理数。

写
\[
 A=T+P,\qquad Q_*= \iota_C K+\iota_P(H+K).
\]
因 \(\delta_\mu=\delta_\gamma-\iota_{C-T}\)，
\[
 v-\delta_\mu(H+K)= A+Q_*-\iota_A(H+K).
\]
左侧与梯度 A 正交，末项逐点与 A 正交。因此
\[
 \|A+Q_*/2\|_{2,\mu}=\|Q_*\|_{2,\mu}/2 .
\]
分部按[真实得分尾界](../../research159/proof.md)用大球截断去除。粗略地由上表及反对称矩阵 \(\|K\|_{\rm op}\le\|K\|_F/\sqrt2\)，
\[
 \|Q_*\|_{2,\mu}\le
 \big(\|C\|_4+\|P\|_4\big)\|\|K\|_F\|_4/\sqrt2+
 \|P\|_4\|\|H\|_{\rm op}\|_4 < .05219 .
\]
这里 P 是新增显式梯度，使用球时必须保留 P 及 \(Q_*/2\) 的中心偏移。

## 2　同时保留场槽和外指标的动量

[mass.py](mass.py) 的代表来自[原频带](../density_patch/staged_transfer.py)的常数至五阶索引。只读取头部，不接触求解器。逐词验证有序、动量、48 元群最小性、轨道大小和代表不重复。[audit.py](audit.py) 用完全齐次对称多项式递推独立求所有非降词数
\[
 D_n(p)=\frac1n\sum_{j=1}^n\sum_{i}D_{n-j}(p-ji),\qquad D_0(p)=1_{p=0}.
\]
零动量给 \(1,62,1178,25491,467909\)，与各阶轨道大小总和相同。

设矩阵或向量的 d 阶核为 \(b_e(R)\)，e 为全部外指标，\(R\) 为剩下的 d 个场槽。每个 W 上按不同外指标值列举一次，K 的相同两槽系数为零。余词按非降序枚举，乘 \(d!/\prod_j n_j(R)!\)。把每个词平方除以 \(\prod_{i\in R}q_i\) 并乘轨道大小，得到白化有序核质量。二矩再乘 d!，对全部外指标精确求和。C 的核依次为 hd.e0、hd.e1、hd.sym 和 \(-1/6\)。

定义 \(B_{d,a}(p)\) 为**所有外指标**与场槽上共同求和的白化平方质量，只留前 a 场槽总动量 p。程序以 \(\binom da\) 个位置子集平均，再按 p 的立方轨道聚合。原质量在轨道上完全相同，故以聚合上端除轨道大小即可。P、K 的每个代表和固定外指标取 \(10^{-38}\) 格向上舍入，分箱因子 12 被所有可能的二项式系数整除。[bins.json](bins.json) 包含精确二矩与分箱整数。

## 3　高阶向量矩

对 \(Y=P,K,C\) 写 \(G=|Y|^2\)。[four.py](four.py) 先用[四顶点估计](../density_multiplier_t/PROOF.md)计算 \(G\) 各阶 Wick 质量上包 \(V_n\)。外指标按顶点 12、34 成对共轭，K 有两个外指标，必须整组共享。对两个顶点选择同组匹配时，共同收缩外指标和 r 个场槽，此对剩下的槽总动量 p 在另一点取负，HS 范平方上包为
\(\sum_p B_{d,d-r}(p)B_{j,j-r}(-p)\)。
跨组匹配没有外指标收缩，此时按已收缩的 r 个场槽动量分块，为 \(\sum_p B_{d,r}(p)B_{j,r}(-p)\)。外指标与场槽合起来总动量为零，块划分在未收缩侧同样可读，故可先分块再 Cauchy。取三个完美匹配给出的上包最小值，乘各点阶乘积除以各边重数阶乘积。按两组间边数 n 累加即为 \(V_n\)，包括不连通图，\({\rm Var}_\gamma G\le\sum_{n>0}V_n\)。

为在 \(\gamma\) 下算八矩，令 \(r_{d,a}=\max_p B_{d,a}(p)\)。这是把 a 个场槽当作输入、余槽及全部外指标当作输出的展开矩阵的算子范平方上端。乘 Y 从 n 阶到 \(m=n+d-2a\) 时，有 \(1\le a\le\min(n,d)\) 个消灭，价格为
\[
 \binom da\sqrt{(n)_a(m)_{d-a}r_{d,a}},
\]
包括全消灭。其余张量指标不受影响。纯产生 \(C_{d,e}^*\) 的平方算子范上端为
\[
 \left\|\sum_e C_{d,e} C_{d,e}^*\right\|_{\rm op}
 \le\sum_{a=0}^d\binom da^2 a! (n)_{d-a}r_{d,d-a}.
\]
这是[正规排序](../density_force_p/PROOF.md)的向量版本。先从每边选 a 个收缩，剩余 \(d-a\) 条消灭、产生的系数是共享外指标及 a 槽后的 Gram 矩阵，范数由相应最大动量箱控制。这也处理无收缩项，零次核保持原次数。所有秩转移相加得非负矩阵 M。从 \(u_n=\sqrt{V_n}\) 出发，连续乘 Y 两次，原有外指标上恒等延伸。最终张量为 \(Y\otimes Y\,G\)，故
\[
 \gamma |Y|^8\le\|M^2u\|_2^2 .
\]
只需三种场各自的有限阶数。所有正根向上舍入至 \(10^{-24}\)。单实方向正核下，审计程序以 Hermite 显式乘法核对各阶转移。

令 \(\sigma=.4251917227372341\)。对 P、K，
\(\mu G\le\gamma G+\sigma\sqrt{\operatorname{Var}_\gamma G}\)，
\(\mu G^2\le\sum V_n+\sigma\|M^2u\|_2\)。
C 用同一二范转移，四范按 \(x+\sigma\sqrt{y-x^2}\) 取 \(x=\sum V_n,\ y=\|M^2u\|^2\)，已查 \(x^2(1+\sigma^2)\le y\) 保证到所用上端为止单调。

## 4　线性 H 的额外估计

[first.py](first.py) 记 \(A_b=\sum_{k=a+b}h(a,k)^2/q_b,\ B_k=\sum_{k=a+b}h(a,k)^2/q_b\)，第一式固定 b，第二式固定 k。白化后 \(\|H\|_F^2\) 是独立实标准高斯平方按 \(A_b\) 加权之和，非零复模与共轭成对计即等价于两个实轴。第 j 个累积量 \(2^{j-1}(j-1)!\sum A_b^j\) 给精确二、四、八矩。对 H 的平方和四次方同时用精确均值与方差转移。

再令 \(Y=\mathrm i H\) 为 Hermitian 矩阵，\(S=\operatorname{tr}Y^4\)，\(\|H\|_{\rm op}^4\le S/2\)。写 \(Y=\sum g_j Y_j\)，\(g_j\) 为实独立标准高斯。由 Fourier 差动量正交，\(g\mapsto Y\) 到 HS 空间的算子范平方为 \(\max A_b\)，且 \(\sum Y_j^2=\gamma Y^2\) 在 Fourier 方向上对角，最大特征值为 \(\max B_k\)。偶多项式高斯谱隙为 2，因此
\[
 {\rm Var}_\gamma S\le \tfrac12\gamma|\nabla S|^2
 \le 8\max A_b\,\gamma\operatorname{tr}Y^6
 \le 40\max A_b\max B_k\,\gamma S.
\]
最后一步对 \(\sum g_j\operatorname{tr}(Y_jY^5)\) 高斯分部。五种导数位置各给 \(\sum_j\operatorname{tr}(Y_jY^a Y_jY^{4-a})\)，在 Y 的特征基用 \(|\lambda_i|^a|\lambda_l|^{4-a}\le (a|\lambda_i|^4+(4-a)|\lambda_l|^4)/4\)，再交换 i、l，得到每项至多 \(\max B_k S\)。使用[四步闭路](../hodge_flow/checked.json)的 g4 为 \(\gamma S\) 上端，得上述真实算子四范。

## 5　复算

从仓库根运行下列命令，默认均为只读比对。另见[源项诊断](../density_score_four/PROOF.md)。

~~~powershell
python -B goal03_dynamic/density_hodge_second/mass.py
python -B goal03_dynamic/density_hodge_second/four.py
python -B goal03_dynamic/density_hodge_second/first.py
python -B goal03_dynamic/density_hodge_second/audit.py
~~~
