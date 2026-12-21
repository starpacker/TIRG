# 主动漂移的二次补偿和真实三维密度界

**同一原相机所处的有限连续稳态，其相对密度的梯度能量上界从 154.965 降至 69.600。** 这一改进同时限制各历史的末端分布。它来自主动三次项在高斯分部中的分配自由度，没有改动物理生成元。

## 1　新的分配

用[原全场形式](../density_gauge/PROOF.md)的符号，\(K=-\Delta_{\rm space}, m=2.974, e=.02, Y=X-.824,\ G=|\nabla_{\rm space}X|^2\)，空间积分归一。取 \(Z=X-z,\ z=.77196158\)。构造实二次向量 A 满足
\[
 \langle KX,A(Z)\rangle=\int(KX)(G-4Z^2),\qquad
 \|A(Z)\|^2\le35\int Z^2G .
\]
原证书曾要求 A 对常数平移不变。这里保留一个明确的零腿线性响应，使主动项的一部分可在空间中精确积分。对每个合法非零输出，新的三次匹配目标为 \(-9 i\cdot j-4\)，仍以有序 i,j 求和。沿用[原增广块](../density_sos/PROOF.md)构造，四次目标为 \(35K_k/(4\cdot30^2)\)，球外和零输出仅检验四次。对[有理矩阵](gram.json)完整检验 39 个块代表、522 个正主元、829 个动量、1177 个三次和 25490 个四次单项式。Schur 补和群平均的平方凸性给上式。[校验](gram_verify.py)另验每个零腿系数为 −4。

记 \(\rho=m+\kappa,\ T=\sum_i K_i/(K_i+\rho)\)。分部向量中的主动部分取 \(e(K+\rho)^{-1}K A(Z)\)。对非零 k，零腿贡献为 \(-8Z_0 Z_k\)，从而该部分的场散度为 \(-8eTZ_0\)。再用 \(\int(KX)Z^2=2\int ZG\)，得到
\[
 \delta_\rho[e(K+\rho)^{-1}KA]=e\int(KX)G-8e\int Z(G-T).
\]
因此在原证明的 \(U(x)\) 加 \(-8eT(x-z)\)，在 \(v(x)\) 加 \(8e(x-z)\)，并将主动平方的 33 换为 35。此改动同时影响线性迹和梯度，漏掉其一会错误估价。多项式的稳态分部依据仍为[有限维尾界](../density_form/PROOF.md)。

## 2　全场核验与稳态推论

[候选](candidate.json)用 \(\lambda=1.26462075,\ \kappa=2.66895821\)，其余参数及二次样条均冻结为有理数。[核对程序](field.py)按原证明对每个壳检查二次型，随后在 280 个区间的 1400 个四次 Bernstein 系数及两侧无穷尾核验。较低的 C 曾给出更小的标量估价，但未通过整个动量球的矩阵验证，没有采用。取 \(V=\delta_\gamma D/2,\ H\) 为正 OU 算子，得到对所有适当 f
\[
 Q(f)=\langle f,(b+\eta H-V)f\rangle_\gamma\ge0,\quad
 \eta=.632310375,\qquad b=43.278024329371240 .
\]
这里 \(b\) 是 \((1-\eta)117.702598569027441\) 的向上外包。对原 \(r=d\mu/d\gamma\)，\(\mathcal E=\gamma|\nabla r|^2=\gamma Vr^2,\ \sigma^2=\gamma(r-1)^2\)。
由[有符号谱约束](../density_high/REPORT.md)有 \(1+\sigma^2\le C+\mathcal E/R,\ R=144,\ C=1.02\)。因此
\[
 Q(r)\le b C-\ell\mathcal E,\quad \ell=1-\eta-b/R>.067147 .
\]
用[同十个 Wick 方向](../density_resolve/PROOF.md)构造 g 和 \(\psi\)，取
\(P=(b+\eta H-V)g+L\psi,\ a=\gamma P,\ d=Q(g),\ p^2=\gamma(P-a)^2\)。
稳态下 \(Q(g,r)=\mu P\)，故
\[
 bC-\ell\mathcal E\ \ge\ (a-p\sqrt{C-1+\mathcal E/R})_+^2/d .
\]
固定[有理试向量](test.json)用原图矩重算。以 s 代表根号，移项后函数为
\(\ell R(s^2-C+1)-bC+(a-ps)_+^2/d\)。
取 \(p\) 上包，先求正支较大根的有理上端，再核对函数已非负且导数为正，直至折点外仍递增。[回执](energy.json)给
\[
 \sigma\le .709455662369069,\qquad\mathcal E\le69.599136508924938 .
\]
[第二套算法](../density_compensate_check/REVIEW.md)独立核对系数分配、实迹、二次型、全部标量区间及 26 个谱价格。

令 \(J=\mathcal E-R\sigma^2+R(C-1)\)。另可保留 \(Q(r-g)\) 和 \(r-1\) 的平方余量，[小 k 的试探](../density_small_k/PROOF.md)在 \(k=.1\) 给 \(J+.1\mathcal E\le8.108253226453299\)，上一谱价格为 15.971581089851。两个数只可择一用于同一项。该结论与原高斯校准、近四维一圈关系和三维临界标度检验分开。

仓库根运行 python -B -X utf8 goal03_dynamic/density_compensate/verify.py。加 --full 复建上游谱界。cone.py、fit.py、potential.py、search.py 只生成候选，验算不依赖优化器。无新样本或确认数据，初态、时间步和曝光内剩余历史仍待控制，原重开和 Gate D 均未满足。
