# 将有符号场乘积和主动辅助向量一起估计的障碍

保留 [density_sos](../density_sos/PROOF.md) 的记号，\(G=|\nabla X|^2\)。
设 \(B(X)\) 为任意光滑逐点标量函数，\(\Pi\) 至少保留原球内所有非零频率。
若对任意场和 B 使用
\[
 \|\Pi B+dA\|^2\le(1+\epsilon)\|B\|^2+
 2d\int [h(X-z) B'(X)+w B(X)]G+d^2 C\int (X-z)^2G ,
 \qquad \epsilon>0,\ d\ne0,
\]
只要 A 满足 \(\int KX A=\int KX G\)，就必有
\[
 C\ \ge\ \max\left\{81h^2/\epsilon,\;
   \frac{288}{11}\left(1+\frac{(1-w)^2}{\epsilon}\right)\right\} .
\]
例如 \(w=0,\ \epsilon=.25\) 时，不管 h 如何选择都要 \(C\ge130.909\)。
以下论证对任意 A 都适用，不要求多项式或散度条件。

取 \(X=c+t\cos(3\theta_1)\)，\(B=q(X-c)\)。有 \(\int BG=0\)，
\(\int KX A=\int KX G=0\)。左侧至少为 \(\|B\|^2\)。
两侧约去此项，除以 \(t^2/2\) 后令 \(t\to0\)，对任意 \(c\ne z\)
和 q 得
\[
 0\le\epsilon q^2+2dhq(c-z)81+d^2 C(c-z)^2 81.
\]
判别式即第一条。

再取 \(\phi=\sum_{9|j|^2=72}\exp(\mathrm i j\cdot\theta)\)，
\(X=z-2+\phi,\ B=q\phi\)。[整数卷积](obstruction.py) 得
\(\int(\phi^2,\phi^3,\phi^4)=(12,48,540)\)。
空间分部给 \(\int\phi^jG=72\int\phi^{j+2}/(j+1)\)。
故
\(\int(X-z)G=0,\ \int(X-z)^2G=132\cdot72,\
\langle\phi,A\rangle=\int\phi G=24\cdot72\)。
由 \(\|A\|^2\ge\langle\phi,A\rangle^2/12\)，再对 q 取最优，得到第二条。

[pilot.py](pilot.py) 保留一组未认证的数值探索。
在 \(z=0,\ L=wG+hK(X^2)/2\) 下，对 B 完成平方可尝试证明
\[
 (1+1/\epsilon)\|A-\Pi L/(1+\epsilon)\|^2+
 \|L\|^2/(1+\epsilon)\le C\int X^2G .
\]
将第一项并入原三维矩阵的最后一列，第二项从四次核中扣除，
按平移不变块交替投影。试算的四组参数中两组在 500 轮内未找到
正裕量，另外两组出现浮点正裕量，均未用于定理或物理定价。
限制适用于所有 B 共用的这类局部支撑，不能外推到已固定 B 的特殊形状。

独立核查直接代入 \(c_j=\cos(2\theta_j)\)，
\(\phi=4(c_1c_2+c_2c_3+c_3c_1)\)。用
\((\nabla_1\phi)^2=576(1-c_1^2)(c_2+c_3)^2\) 及各轴独立的
\(\int c_j^{2n}=\binom{2n}n/4^n\) 展开，得到
\(\int (G,\phi G,\phi^2 G)=(864,1728,12960)\)。无需分部或复模式计数。

~~~powershell
python -B -X utf8 goal03_dynamic/density_joint/obstruction.py
python -B -X utf8 goal03_dynamic/density_joint/real_check.py
~~~
