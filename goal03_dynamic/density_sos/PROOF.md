# 原三维球上主动三次项的代数压缩

令 \(K=-\Delta_{\rm space}\)，空间梯度为 \(3\nabla_\theta\)，
\(X\) 为原半径 3 Fourier 球内的实场，\(G=|\nabla_{\rm space}X|^2\)。
所有空间积分按单位质量归一。存在实二次向量场 \(A(X)\)，仍取值于原球中，满足
\[
 A_0=0,\quad A(X-ce_0)=A(X),\qquad
 \int(KX)A(X)=\int (KX)G,\qquad
 \boxed{\ \|A(X)\|^2\le 33\int(X-c)^2G\ }\tag{1}
\]
对任意实常数 \(c\) 成立。特别地，
\[
 \left(\int(KX)G\right)^2
 \le 33\|KX\|^2\inf_{c\in\mathbb R}\int(X-c)^2G .
\]
(1) 保留一个有符号收缩，未声称 \(\int G^2\) 也满足同样的系数。

## 屏蔽任意频率权下的迹

\(A_k\) 只含 \(i+j=k\) 的二次项，其中 \(i,j\ne0\)。
因此对任意实偶 Fourier 乘子 \(p\)，场空间
\(\operatorname{div}(pA)=0\)。用实基变换的复线性延拓取迹，
对输出 \(k\) 求同指标偏导必遇到一条零腿，其系数为零。

取任意质量 \(r>0\)，\(Q_r=K+rI\) 且 \(Y=X-b e_0\)，则
\[
 \langle Q_rY,Q_r^{-1}KA\rangle-
 \operatorname{div}(Q_r^{-1}KA)=\int(KX)G .
\]
这允许在只消去这一项的辅助向量中用 \(Q_r^{-1}KA\)。
\(\int YG\) 等其他项仍各自保留，任意辅助场与 A 的交叉项也须另计。
未把 A 代回物理生成元或修改其平稳分布。

## 有理 Gram 证书的定义

球内 \(X_{-i}=\overline X_i\)，\(K_i=9|i|^2\)。每个合动量 k 取所有无序对
\(i\le j,\ i+j=k\)（字典序），删去 \((0,0)\)。
令 \(z_k(i,j)=(2-1_{i=j})X_i X_j\)。对 \(k\ne0\)，
\(\sum z_k=(X^2)_k\)，且
\(G_k=\sum(-9i\cdot j)z_k(i,j)\)。
下文先按绝对值升序取 k 的 39 个轨道代表，即 \(0\le k_1\le k_2\le k_3\)。

[gram.json](gram.json) 中 \(T=30,\ C=33\)，所有 entries 都以 denominator 为分母。
按代表 k 的字典序、每个 k 内无序对的字典序，依次读取对称矩阵 \(H_k\)
的下三角行（含对角）。仅在 \(0<K_k\le81\) 时，每行之后多读一个
实数 \(a_k(i,j)\)。这时增广块为
\[
 M_k=\begin{pmatrix}H_k&a_k\\a_k^\top&1\end{pmatrix}.
\]
其余 k 直接用 \(M_k=H_k\)。全部矩阵正定，故活跃块有
\(|a_k^\top z_k|^2\le z_k^*H_k z_k\)。

对每个代表 k 的各有符号轴置换 \(g\)，由该块在输出 \(gk\)
产生一个试值 \(T\sum_{i,j}a_k(i,j)z_{gk}(gi,gj)\)，只取原无序位置一次。
对所有映至该输出的 g 平均，定义 \(A_{gk}\)。其余输出为零。
反号对称保证实场性。置 \(o_k\) 为轨道大小，\(z_k^g\) 为上述换指标列。
下面两条都是有理多项式恒等式，其核验方法见后文。
\[
 \begin{aligned}
 &\sum_{k\ {\rm active}}\frac{o_k}{48}\sum_g
 K_k X_{-gk}\sum_{i,j}(T a_k(i,j)+9i\cdot j)z_k^g(i,j)=0,\\
 &\sum_{k}\frac{o_k}{48}\sum_g
 (z_k^g)^*\left(4T^2H_k-C K_k {\bf1}{\bf1}^\top\right)z_k^g=0.
 \end{aligned}
\]
第一条给三次式等值，第二条结合 Jensen、Schur 补和 Parseval 给
\[
 \sum_j |A_j|^2\le
 T^2\sum_k\frac{o_k}{48}\sum_g(z_k^g)^*H_kz_k^g
 =\frac C4\sum_j K_j |(X^2)_j|^2=C\int X^2G .
\]
同时逐个输出核对 \(A_k\) 中 \(X_0X_k\) 系数为零。
将上述不等式用于 \(X-ce_0\) 即得 (1)。

## 独立复算

[audit.py](audit.py) 不导入参数搜索程序，不对三、四次单项式作群归类。
它枚举全部 48 个置换，分别累加所有模式多重集的整数系数。
矩阵去分母后，用无分数消元核对各阶顺序主子式严格为正。
审计覆盖 829 个合动量、522 个正主元、122 个含零腿二次系数、
1177 个三次词和 25490 个四次词。未涉及的常数场纯零模对应两边恒零。
核验只需标准库。

~~~powershell
python -B -X utf8 goal03_dynamic/density_sos/audit.py
~~~

[model.py](model.py) 将同一单项式轨道的系数归一到一道约束，
[propose.py](propose.py) 在这些仿射条件与带正裕量的半正定锥间作投影，
[fit.py](fit.py) 将数值提议舍入后逐个约束精确修正一个变量。
如需重新拟合，可在空副本中用 NumPy 运行 fit.py 再执行 audit.py。
数值搜索不参与证书有效性判定，系数 33 未作最优性声明。
