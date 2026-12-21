# 三个早槽的正范时间积分

在原三维稳态读出中，保留第四次力后的符号直到取范，再按解析权积分，三早槽代价仅比同口径十点筛查增加 .00564 微。这个比较仍以给定的上游 18 点核和精确算术为条件。本文核算正范的格内积分，未给出上游插值、求积及浮点的区间证书。

## 1　先分解有符号的时间核

采用 [单末腿](../density_lag_three_early/REPORT.md) 的单位、时序与 [完整高低分解](../density_lag_three_high/REPORT.md)。使用前者 18 点 Gauss–Legendre 节点上的核系数，在 \([0,4]\) 做 17 次插值。令 \(L\) 是这 18 个 Lagrange 基的行向量，首反向标记为 i，剩余两早槽为 s，整格为 k。给定这三个参数，真实传播和静态联合球对源核均为线性。曝光词要先按完全相同的三参数合并。

在所有早槽时刻 b 之后落标记的部分，令 \(\tau=k+v,\ 0\le v\le1,\ z=T-b-\tau\)，其中 T 是末帧。去掉固定振幅后，时间权为
\[
 z\int_0^1 e^{-\beta z(1-u)} L(zu)\,du,\qquad \beta=h\sum_{j\in E}q_j .
\]
指数按 18 次展开后 u 最高 35 次，18 点 Gauss–Legendre 数学上精确。v 最高 36 次。在标记早于 b 时，按标记所落整格 \(\ell\) 先积掉纯指数，另乘 \(L(T-\ell-\tau)\)，升至同一次数。对应传播最长物理时间取 \(h\tau\)，因为真实标记在 \([\ell,\ell+1]\) 内。详见 [grid3.py](grid3.py)。各 v 小格以线性因子相乘和 Horner 法给出 Bernstein 控制向量。

为核算指数余项，由精确正交关系
\(\sum_j L_j(x)^2/w_j=\sum_{\ell<18}(2\ell+1)P_\ell(x/2-1)^2\le18^2\)，其中归一权 \(\sum w_j=1\)，故 \(\sum_j|L_j(x)|\le18\)。振幅 m 的一项逐点误差不超过
\[
 18|m|z_{\max}(\beta z_{\max})^{19}/19! .
\]
按标签相加后，ddc 与 dac 最大分别约 \(1.60\,10^{-9}\) 与 \(1.10\,10^{-10}\)。[enclose.py](enclose.py) 用该标量乘每个单位源的价格之和单列支付，传播时间取最大。比较原十节点与新控制向量在原节点的值只用于查错。未以该浮点差值估误差。

## 2　正权积分与时间平方均值

在 C 个小格之一，令 \(U\in[0,1]\) 为小格内坐标。对 d 次 Bernstein 的第 j 项，质量为 \(1/[C(d+1)]\)，归一化后 \(U\sim\mathrm{Beta}(j+1,d-j+1)\)。这个记号只表示一个确定积分。先对有符号核作正基分解，对每个控制向量独立取物理场范，最后求和。因此可以逐列选用多个上包中的较小值。无需假设这些上包的最小值对输入是凸的。

真半群每段用 [移动权递推](../density_move_p/PROOF.md)，相对漂移和中心矩取 [实部产生算符上包](../density_force_p/PROOF.md)。从力到最迟的剩余早槽，只有第一段时间 t 可变。令 \(r_0\) 是这个槽的整帧时刻，没有未读槽时取零。小格 c 上 \(t=h[k-r_0+(c+U)/C]\)。源增长按总上限 \(e^{a(hr_0+t)}\)，其中 \(a=2\cdot40.497/p\)。把对应递推写为
\[
 R_A(t)=\sqrt{V_A^2+t H\sum_i n_i^2R_{A-i}^2(t)}
 + t F_A e^{a(hr_0+t)} .
\]
这里 H 是热项系数，\(F_A\) 是该段所有源除去增长后的上端，均与 t 无关。对 \(S_{A,m,g}=\{\mathbb E[t^m e^{gt}R_A^2(t)]\}^{1/2}\)，Minkowski 给
\[
 S_{A,m,g}\le
 \sqrt{V_A^2 M(m,g)+H\sum_i n_i^2 S_{A-i,m+1,g}^2}
 +F_A e^{ahr_0}\sqrt{M(m+2,g+2a)},\qquad M(m,g)=\mathbb E[t^m e^{gt}].
\]
启动 \(m=0,g=2\omega_A\)，上包该段末带增长的平方均值。此后每段时长固定，继续以时间平方均值传递，源系数乘 \(e^{ahr_0}\sqrt{M(0,2a)}\)。最后一次 Cauchy 给出所需的一阶时间平均。\(M\) 采用 \(\mathbb E U^r=(j+1)^{\overline r}/(d+2)^{\overline r}\)，正指数取 23 次 Taylor 加 \(M(m,0)(g t_{\max})^{24}e^{gt_{\max}}/24!\)。这里只需 \(0\le m\le4\)。

[beta3.py](beta3.py) 结合原高支对称化、占数及 [时间平方价格](beta4.json)。可复用版本 [beta_move.py](beta_move.py) 在正常导入 tighter、pweight 和 fockbound 后先设 pweight.drift=fockbound.drift，调用 Beta(i,s,k,E,weighted,cells,degree) 后按 p 求值。E 与 weighted 各子集均按 Wick 次数、控制列 \(c(d+1)+j\) 给出平方上界。接口适用于至多两个剩余槽。本组高支若小格只取最长时长，则四等分也要 7.56196 微。采用时间平方均值后为 7.10709。

## 3　低支的两个第五次力积分

[lower.py](lower.py) 从显式回流后的同一张量重建低支的 [分频 Gram](lower.json)。同刻端点仍用原有符号结果。第五次力时刻不早于 b 时，复用第一节的 Bernstein 权，每个控制向量先按 Wick 次数作原计价，取最长时刻的非负增长。第五次力时刻早于 b 时，按零时刻组 A 将 b=1,2,3 的同频 \(\lambda\) 贡献组成 3 阶方阵。其时间向量的第 b 列为
\[
 L\int_0^1\exp[-(hQ(1-u)+h\lambda u)L]\,du,\quad L=(b-\tau)_+,\quad Q=\sum_{j\in A}q_j.
\]
每个小格上 L 为仿射。展开至 43 次，\(L^{j+1}\) 的系数是
\((-1)^j\sum_{s=0}^j (hQ)^{j-s}(h\lambda)^s/(j+1)!\)。
每列余项 \(\epsilon_{\lambda b}\) 以 \(L_{\max}^{45}\max(hQ,h\lambda)^{44}/44!\) 上包。每一阶范另加
\(\sqrt{\sum_\lambda(\sum_b \epsilon_{\lambda b}\sqrt{G_{\lambda,bb}})^2}\)，再经过原非负算子范矩阵。[lowprice.py](lowprice.py) 在原十点上对照各组的费用，再切换正基。低支端点只使用原二范中心，保持不变。

## 4　代价与复算

[所有组合](lowprice.json) 均以原三壳同一个联合球支付。行名带 _g 时低支亦用新中心矩。各数以微单位计，三组价在最后合球时不直接相加。

|时间处理|高支|低支含新中心|合球|
|---|---:|---:|---:|
|原十点筛查|7.101717|.785058|7.881238|
|一格正基|7.149744|.789895|7.934094|
|四等分正基|7.107093|.785325|7.886882|

[verify.py](verify.py) 以独立 52 点求积查验指数幂矩，对含同时早读、不同早读、重复 d 的控制向量直接积分原移动权递推。抽取三个代表的六组 p 与梯度系数，平方均值法相对直接积分比值为 1.00060 至 1.00345。全部复算均为确定计算。默认核验回执，--algebra 从 Gram 重建全部价格，--full 另以私有缓存重建低支 Gram。上游高支 Gram 复算沿用 [原入口](../density_lag_three_end/REPORT.md)。在仓库根运行。

~~~powershell
python -B -X utf8 goal03_dynamic/density_bern_three/verify.py
python -B -X utf8 goal03_dynamic/density_bern_three/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_bern_three/verify.py --full
~~~

未新增样本或轨迹，未访问确认集，未更新初态或时间步误差。这里处理的是一个三维连续稳态余项的计价环节，不能单独确定读出符号或临界指数。
