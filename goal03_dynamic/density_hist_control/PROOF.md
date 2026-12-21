# 相机漂移四矩的低阶有符号约束

在三维原驱动连续稳态，固定两台相机不变，漂移四次方的低阶 Wick 分量可以在付密度费用前逐词抵消。再加 \(\mu L\psi=0\) 可消除其中一部分低频梯度方向。这里用的是[历史投影差](../density_history_center/PROOF.md)允许的两个多项式 \(A_\pm\)。负向真实漂移还有 \( -2OT_r\)，它仍须单独处理，本文不给余速四矩。

## 1　只求目标次数以内的有符号项

取 \(x=|A_\pm|^2,\ Z=x/2,\ F={\cal R}(x^2)\)，实度量含每对共轭的两个方向。\({\cal R}\) 是立方群平均。\(\mu F=\mu|A_\pm|^4\)。比较律 \(\gamma\) 下 \(Z\) 在白化 Wick 基上的展开为 \(\sum z_H :Y_H:\)。H 是升序多重集，\(Y_i\) 是 \(\sqrt{q_i}(X-.824e_0)_i\)，\(q_i=2.974+9|i|^2\)。每个 H 都守恒且 \(z_{-H}=z_H\) 为实数。沿用[可见一次控制](../density_history_center/center.py)的原两组 \(\alpha=17/40,23/40\)，先删纯可见 Wick 词再加入该线性项。[low.py](low.py)只调用其原始有向分块，另行计算系数中点和半径，保留符号。

将第二个因子写成 \(\bar Z\)。固定收缩词 T、自由部分 B 和 C，有 \(T+B,T+C\) 两个非降序输入词。对 \(Z\bar Z\) 的输出词 \(B+(-C)\) 贡献为
\[
 z_{T+B}z_{T+C}m_T
 \binom{T+B}{B}\binom{T+C}{C},\qquad
 m_T=\prod_j n_j(T)! .
\]
加法表示合并再排序，二项式为各动量占数二项式的乘积。令 \(l=|B|,j=|C|\)。先取 \(l\ge j\)，不同长度时乘二。交换两个因子给反号输出，但逐词配合全体动量反号后仍是同一个系数。要得到非恒定的前五阶，只需 \(j=0,1,2\)。

* \(j=0\) 时 B 的总动量必须为零，在较短顶点直接查 T。
* \(j=1\) 时 C 的唯一动量是 B 的总动量，保留球内时查 \(T+C\) 并乘可选的 C 槽数。
* \(j=2\) 时以 T 为键，较短顶点的两个自由槽按位置枚举。[low.c](low.c)对 \(l=2\) 配对，[fifth.c](fifth.c)对 \(l=3\) 在较长顶点逐个选择三槽并连接同一个 T 的二槽表。相等动量的多个位置均分别入表，位置数的乘积正是两项二项式。

这覆盖全部 \(1\le l+j\le5\)。一至四阶按守恒反求末腿，直接用前 \(n-1\) 腿的组合编号，最后群平均。第五阶因完整标签较多，先将[压缩生成元](../density_patch/operator.gz)的 10,745 个五阶代表展开成定向词，逐一检查守恒与互不重叠，再用前四腿的组合编号映到相应代表，直接求轨道总和。完整词最高五阶的系数都保存下来。高于五阶的质量采用[四顶点分阶上端](../density_hist_energy/rotated.json)的 by_degree，乘 16 从 \(Z^2\) 换为 \(x^2\)。没有丢弃高阶。

## 2　算术核验和数据格式

原有向顶点系数在 \(S=10^9\) 网格上向远离零的方向舍入。两个码 a,b 的真乘积与 \(ab/S^2\) 差至多 \((|a|+|b|+1)/S^2\)。第一层先合并整词，再将中点向下整到 \(1/S\)，半径向上取整时吸收余数。所有中间和在 64 位有符号范围内，以每词最大重数和最大项或以绝对值总和核验。第二层有符号整数和非负半径分别计算。对整数码 \(v\pm e,w\pm f\) 采用 \(vw\pm(|v|f+|w|e+ef)\)，每项乘标记计数。输入 \(|v|<5\,10^8,e<10^6\)，故其中乘积在 64 位内。\(l+j\ge1\) 时 \(m_T\le120\)，原生程序中单次额外乘数不超过 1440。累计用有符号 128 位。二槽表至多四千万条，内积对数不超过其平方。第五阶则至多 \(2.7\,10^6\cdot20\) 个三槽记录和 220 万个二槽记录，单槽和空槽连接数更小。即使把每一阶每个分支的结果累加到同一个整数格，\(6\cdot(1.6\,10^{15}+2\,10^{14})\cdot1440\cdot(5.01\,10^8)^2<2^{127}\)。[独立复核](verify.py)在六个单位轴向有符号模和零模上枚举每对输入、反号重数和全部收缩组合，对比原生一至五阶输出和误差码。

A1、A-1、B1、B-1 是四个通道的文件前缀，正负 1 给方向。无后缀 JSON 为一至四阶，_five.json.gz 为第五阶。每行依次给代表 H 的字节十六进制、轨道大小 o、总中点 v、半径 e。乘 \(4/S^2\) 得 F 在白化**轨道平均**上的系数 \(4(v\pm e)/S^2\)。这个基向量的范数平方为 \(m_H/o\)。若换为归一正交基则系数再乘 \(\sqrt{m_H/o}\)。每个过程单线程使用确定性枚举，无物理抽样。

## 3　低次真实稳态修正和条件矩阵

对前 d 阶取 \(d=4,5\)。令 \(\psi\) 为至多 \(d-2\) 阶的不变多项式，\(J=L\psi\)。因真实漂移至多三次，J 在前 d 阶及常数中闭合，故此处用压缩生成元的列不漏高频。真实平稳积分给 \(\mu J=0\)。[control.py](control.py) 在高斯正交基中用最小二乘选择方向，只有保存在 trial 的 \(10^{-15}\) 格试探进入核验。trial 代表未白化轨道平均的系数。逐行以有理 L 列乘 \((\prod_{j\in H}q_j)^{-1/2}\)，根号取 \(10^{-30}\) 格包围，再按上述有符号区间合并。将 J 乘 \(i/16,\ i=0,\ldots,16\) 中任一项，记
\[
 a=\gamma J,\quad w^2=\gamma(J-a)^2,\quad
 v\ge\mathrm{Var}_\gamma(F+J),\quad b\ge\gamma F .
\]
b 用原四阶上端。v 为按阶相加的低阶和高阶价格，二者正交。以同一密度半径 \(\sigma\le.4251917227372341\)，
\[
 \mu |A_\pm|^4 \le b+a+\sigma\sqrt v .
\]
这是 actual_fourth 的来源。without_control 取 \(J=0\)。rotated_norm2 为 \(b^2+v|_{J=0}\)，只上包 \(\gamma F^2\)，不直接上包未做群平均的八阶矩。

再用[条件矩阵证明](../density_hist_hs/PROOF.md)的记号，令 \(\ell\) 为独立参考记录的损失经条件积分和群平均后的场函数。于是 \(0\le\ell\le\lambda\)，记 \(m=\gamma\ell\)，原式 (2) 给 \(m\ge z\)。熵变分后的目标至多 \(\lambda I+\mu(F+J-\ell)\)。对 \(u>0\)，配方后
\[
\begin{aligned}
 \mu(F+J-\ell)
 &\le b+a-m+u\sigma^2+
   \frac{\gamma(F-\gamma F+J-a-\ell)^2}{4u}\\
 &\le b+a+u\sigma^2+\frac v{4u}
 -\left(1-\frac{2b+\lambda}{4u}\right)m
 +\frac{w}{2u}\sqrt{\lambda m-m^2}.
\end{aligned}
\]
用到了 \(F\ge0,\ \gamma\ell^2\le\lambda m\) 以及 J 去均值后的 Cauchy。末两项写成 \(-d_0m+p\sqrt{m(\lambda-m)}\)，\(d_0>0\)。在 \([z,\lambda]\) 上，若 \(2z\ge\lambda\) 或 \(p^2(\lambda-2z)^2\le4d_0^2 z(\lambda-z)\)，最大值在 z。其余情况为 \(\lambda(\sqrt{d_0^2+p^2}-d_0)/2\)。将上端加 \(\lambda I\) 后开平方给 matrix_rms，\(i=0\) 给 matrix_no_control。两项只用于条件矩阵法。允许针对四矩与条件矩阵分别选择修正。

## 4　数值、独立检查与用途

|相机方向|旧四矩|[四阶校正](checked.json)|[五阶校正](five_checked.json)|五阶无控制|条件矩阵式|直接四范平方|
|---|---:|---:|---:|---:|---:|---:|
|A 正|2.035039|1.890255|1.571781|1.817843|1.274609|1.253707|
|A 反|3.143899|2.906047|2.431203|2.785635|1.583672|1.559232|
|B 正|1.985539|1.839026|1.530402|1.763675|1.258020|1.237094|
|B 反|3.039352|2.808670|2.350934|2.689398|1.558250|1.533276|

旧四矩取自[立方群平均证书](../density_hist_energy/checked.json)。后两列同为 \( (E\|M\|^2+\mu e)^{1/2}\) 的上包，M、e 沿用[条件矩阵法](../density_hist_hs/PROOF.md)的定义。直接四范平方这列更紧，因为条件 Jensen 直接给 \(E\|M\|^2+\mu e\le\mu\|V\|^2+\mu e\le\mu x^2\)。调用 control.matrix_best(row) 会取两者中较小值。矩阵式中的熵和参数沿用上游，亦可用 control.price(cam,tag,lam,info,k,degree=5) 对其他合法参数计算。

第五阶允许三次稳态试探，仅 A 正的常数移动就达到 \(-.22879437779\)。[逐列复算](verify_generator.py)直接用原动量点积得到主动二次系数，逐槽替换、按剩余槽子集提取 Wick 收缩，不依赖生成元的有向轨道预聚合。全部 65 列和 63,943 条非零记录与原压缩有理生成元精确一致。低阶改进没有用到 \(\gamma|\nabla\rho|^2\le28.216559\)。第六阶以上未解得更细的频率分布，未以此额外削减上端。

按以下顺序从根目录复算，要求支持 128 位整数的 C 编译器。默认不覆盖已有回执。无新轨迹、观测修改或确认集访问。继承原密度证书条件。本结果为连续稳态的历史上包输入，没有证明准备律、有限步长或临界标度。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_control/verify.py
python -B -X utf8 goal03_dynamic/density_hist_control/verify_generator.py
python -B -X utf8 goal03_dynamic/density_hist_control/low.py
python -B -X utf8 goal03_dynamic/density_hist_control/fifth.py
python -B -X utf8 goal03_dynamic/density_hist_control/control.py
python -B -X utf8 goal03_dynamic/density_hist_control/control.py --five
~~~
