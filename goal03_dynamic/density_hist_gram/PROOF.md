# 隐藏漂移四矩的高阶交叉收缩

原三模漂移 \(A_\pm\) 在立方平均后，8 至 12 阶且 \(\lambda\ge144\) 的高斯平方质量上端降至 A 两向 1.242088、2.611852 和 B 两向 1.206832、2.469507。这里估价的是[历史项中多项式部分](../density_history_center/center.py)的 \(F={\cal R}|A_\pm|^4\)，\({\cal R}\) 为 48 元立方群平均。反向剩余速度另付。本项单独不能推出物理漂移四矩或 KL。未读样本、轨迹或确认集。

## 一　每条边上的二次型

照[原四顶点图](../density_hist_energy/PROOF.md)，令 \(Z=|A_\pm|^2/2\)。用原始
[整数上包](../density_history_filter/moments.py)中白化 Wick 词 H 的 \(V_H/10^8\) 覆盖 Z 相应系数的绝对值，记全非负多项式为 \(\widehat Z\)。每个 H 的总动量为零。记 \(m_H\) 为各标签重数阶乘之积，\(H=A+T\) 时写 \(\binom HA=m_H/(m_Am_T)\)。以下的图均计算 \(\widehat Z\) 的上包。白化后所有 Wick 缩并具有非负重数，故 \(\widehat F=4{\cal R}\widehat Z^2\) 逐词盖住 F 的绝对值。

将 d 阶对称核的 r 个有序槽和其余 \(d-r\) 槽分为两侧，对相同多重集的有序排列采用单位常向量。所得矩阵为
\[
 M_{dr}(A,T)=\binom{A+T}{A}V_{A+T}
       \sqrt{m_Am_T/D_{dr}},\qquad D_{dr}=10^{16} d!\binom dr.
\]
这是把每个有序标签序列的系数 \(m_H V_H/(10^8d!)\) 乘两侧排列数的平方根。设
\[
 K_{dr}(A,B)=\sum_T m_T\binom{A+T}A\binom{B+T}B V_{A+T}V_{B+T}.
\]
则 \(M M^\top\) 的元素是 \(\sqrt{m_A m_B} K_{dr}(A,B)/D_{dr}\)，按 A 的总动量分块。沿 r 条边连接 a,b 两个顶点，剩余张量的平方范为
\[
 C_{abr}(g)=
 \frac{\sum_{A,B} m_A m_B K_{ar}(A,B) K_{br}(gA,gB)}{D_{ar}D_{br}} .
 \tag{1}
\]
这里 g 从左组指到右组，共轭反号由整核的反号不变性吸收。每个原核附有 4 元稳定子群，生成元是同时反射 x、y 和单独反射 z。程序逐个检查其余同轨道输入的 V。六阶只由两个三次项生成，两向完全相同，因此同一相机只装载一次。

对 r 为 0、1 时每个动量块至多有一个短标签，(1) 由总迹及各单槽迹直接给出。对 r 为 2 时，[gram.c](gram.c) 按 T 分桶，保留同总动量的整个两词 Gram 矩阵，逐 g 作整数点积。所有槽选择枚举位置，故重复值精确计入两个二项式。

对 r 为 3 时，只有跨组边可能出现，因为本次 \(n\ge8\) 而 \(a+b-6\le6\)。先求 \(\overline C_{ab3}=E_g C_{ab3}(g)\)。在三词对 \((A,B)\) 上取共同群作用以及对调，K 对称。设 O 为此 96 元群的轨道，\(h_O=96/|O|\)，\(w_{dO}=\sum_{(A,B)\in O}K_{d3}(A,B)\)。则
\[
 \overline C_{ab3}
 =\frac{\sum_O h_O m_A m_B w_{aO}w_{bO}}{96 D_{a3} D_{b3}} .
\]
程序仅取 T 在 4 元稳定子群下的代表，乘其轨道大小。各桶先取三角对并将不同位置的贡献翻倍。每个对的两个顺序均考察，将首词最小像固定，再在所有并列群元间求第二词最小像，达到该有序对的总重数就是 h。槽选择中的相同标签可能有多个不同位置，三角翻倍同样保留这些项。

## 二　四至六条边的另一侧

对 \(r\ge4\) 两边未缩并的词各至多两槽。[outer.c](outer.c) 从短侧精确计算 (1)。令
\[
 U_r(A,B)=\sum_{|T|=r}m_T\binom{A+T}A\binom{B+T}B V_{A+T}V_{g(B+T)},
 \qquad |A|=a-r,\quad |B|=b-r .
\]
则 \(C_{abr}(g)=\sum_{A,B}m_A m_BU_r(A,B)^2/(D_{ar}D_{br})\)。四槽按 T 与 gT 的整数桶配对。对第二列剩余标签先作逆旋转以便与第一列使用相同动量块。随后
\[
 (r+1)U_{r+1}(A,B)=
 \sum_i (1+n_i(A))(1+n_i(B))U_r(A+i,B+i).
\]
事实上对固定 \(T'=T+i\)，右式配对相对于 \(U_{r+1}\) 的单项因子为 \(n_i(T')\)，求和为 \(r+1\)。程序核验每次整除。四元子群可在 g 左右独立作用，并有 \(C_{abr}(g^{-1})=C_{bar}(g)\)，故只算 7 个代表，再重构全部 48 个 g。逐个自积核对转置小侧所得的原迹、单槽或双槽平方和。

## 三　图总和与扣减

顶点次数 \(a,b,c,d\)，边数按 12、13、14、23、24、34 排列为 \(i,j,k,l,m,s\)，则同阶条件为
\(n=a+b-2i=c+d-2s\)。完整配对数是 \(a!b!c!d!/(i!j!k!l!m!s!)\)。对三个完美匹配，先收缩匹配边再作 Cauchy，各图的两因子为
\[
 (C_{abi}(1),C_{cds}(1)),\
 (C_{acj}(g),C_{bdm}(g)),\
 (C_{adk}(g),C_{bcl}(g)).
\]
没有三槽的匹配，先逐 g 取乘积平方根的最小，再平均。含三槽的匹配单独按
\(E_g\sqrt{C_1 C_2}\le\sqrt{(E_g C_1)(E_g C_2)}\)
计费。各合法平均上端再取最小，从而不会把平均值用作某个 g 的点态上端。乘图重数，逐 n 汇总再乘 16，得 \(\|\Pi_n\widehat F\|_2^2\) 上端 raw。

[低频反算](../density_hist_eight/PROOF.md)中 \(4a_H/10^{18}\) 是系数先取绝对值以后，再乘法并作立方轨道平均的下端，故也被本次的正系数核盖住。对 \(n=8,\ldots,12\) 从同一全非负上端扣去
\[
 \sum_{|H|=n,\lambda_H<144}\frac{16m_H a_H^2}{10^{36}o_H},
\]
\(o_H\) 为轨道大小。余下 high 控制该阶任一未计高频的原有符号系数总平方质量。[终表](checked4.json)中 high_total 用分数合计后向上舍入。low 仅展示扣款，显示值也向上舍入，调用者应直接使用 high，不能另扣 low。低阶的已用投影和密度配方均在别处合并。

## 四　整数与独立核查

未归一迹为 \(\sum_H m_H \binom dr V_H^2\)，[双三槽核](gram.c)检查其小于 \(2^{63}\)，[长边核](outer.c)检查四槽迹小于 \(2^{58}\)。每个非负单项和每个完整 Gram 元均受两侧迹几何均值控制。桶内三角加倍时一对非对角和不超过相应的两对角和，四元代表加权后迹保持。三槽的最终轨道合并另查 64 位加法，汇合平方乘稳定子后检查 128 位乘加。双槽和长边的完整平方和不超过两迹乘积。五、六槽未除的递推和分别小于 \(5\cdot2^{58}\)、\(6\cdot2^{58}\)。短侧编码只用整数。所有开根取有理上端，网格 \(10^{-32}\)，显示精度 \(10^{-21}\)。

[audit.py](audit.py) 在含零和轴星的非球对称小核上直接构造每个未合并矩阵，逐项检查 1200 个双槽有向点积、全部动量块自积和 16 个三槽平均。[audit4.py](audit4.py) 在额外包含平面对角线的小核上独立算 672 个长边点积，覆盖重复标签和空余词。两次均使用确定性整数系数。

在仓库根执行。第一次回读对照双三槽表，第二次检查长边表。第三行保留只改双三槽、长边沿用 [Schmidt 分块](../density_history_schmidt/PROOF.md) 的对照，第四行是完整结果。无需另行生成物理轨迹。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_gram/grams.py
python -B -X utf8 goal03_dynamic/density_hist_gram/outer.py
python -B -X utf8 goal03_dynamic/density_hist_gram/check.py
python -B -X utf8 goal03_dynamic/density_hist_gram/check.py --exact4
python -B -X utf8 goal03_dynamic/density_hist_gram/audit.py
python -B -X utf8 goal03_dynamic/density_hist_gram/audit4.py
~~~
