# 全部曝光的第一次反向转移与带方向的抵消

在原三维主动有限盒，五帧 A 的高阶同刻源与曝光内的第一项高度反相关。保留导数的实际作用位置后，六至八阶的合并向量范约为 20.87。抹去该位置会把它低估为 9.60。此处只有比较高斯下的常数投影和前两次力的输入误差已有严格数值保证，尚不能判定完整读数。

## 从真实传播到同刻向量

沿用[五帧分解](../static_bridge/PROOF.md)及[反向标记](../density_mark/REPORT.md)。三个插入从晚向早编号，在第三个插入切开。早帧动量多重集 E 共有八种。用真实稳态的反向半群把早帧传到切点。反向相对 OU 的漂移为 \(D^-=2\nabla\log r-D\)，其中 \(L=-H+D\cdot\nabla,\ r=d\mu/d\gamma\)。在第一个反向漂移处分开，未遇到该漂移的项只需 OU 阻尼。因四个观测槽无相反动量，不产生额外收缩。第一次遇到该漂移的其余项保留真实分时传播。写成
\[
 10^6 J_{\rm dyn}=\mu C+J_{\rm mark},\qquad
 C=\sum_E X_E D\cdot\nabla U_E .
\]
这里 \(U_E\) 含在切点以晚的两次力和各读数、早腿的 OU 阻尼、完整时间积分和 \(10^6/h^2\)。\(h=1/250\)。**所有普通零模幂一起计算**，因此不能再叠加[旧的部分历史](../density_triad/REPORT.md)。\(J_{\rm mark}\) 在本式也已乘 \(10^6\)。

- [全阶多项式和时间核](../density_all_pre/REPORT.md)在 60 条时间词上生成 6409602 个切点词。按每个 E 的稳定子汇总。
- [独立整数路径与指数区间](../density_full_gamma/PROOF.md)给 \(\gamma C\in[11.7033381755636175787666690287513453915726,11.7033381755636175787666690287513453915727]\)。\(a,d\) 两组各约 +27.733 和 −17.419。用真实的生成元顶点，平均律为比较高斯。物理平均还需 \(\gamma[(r-1)C]\)。
- [逐词定点复算](../density_pre_exact/PROOF.md)将原浮点输入在最后一次力之后的二范误差控制在 \(1.660\,10^{-9}\) 微单位以内。该费用只覆盖上游。后续浮点计算另计。

令 \(S=10^6\Pi_{6:8}T_h,\ Z=H^{-1}S\)。稳态方程给 \(\mu S=\mu D\cdot\nabla Z\)。记
\[
 G=\sum_E X_E U_E,\qquad W=\sum_E(\nabla X_E)U_E,\qquad
 \mu(S+C)=\mu D\cdot M,\quad M=\nabla(Z+G)-W .
\]
这是有限多项式的等式。对称性只允许对整个向量协同旋转后取平均。\(W\) 在三个插入前后的静态回代之间决定了剩余方向。将 D 先作用在 \(X_E U_E\) 会错误地让漂移也作用在连接到更早时刻的那个读数上。

## 离散轨道公式

以中心化 Wick 词 H 记规范动量多重集，\(o_H\) 为立方群轨道大小，\(\sigma(H)=\prod_j n_j!\)，\(w_H=\sigma(H)/(o_H\prod_{j\in H}q_j)\)。这里 H 在下标里是词，在 \(H^{-1}\) 中为正 OU 算子。记 \(z_H,g_H\) 为 Z、G 的轨道总系数。由[与 S 相同的定点输入](../density_middle/sources.json)补入[另列的 76 个词](../density_overlap/source.py)。计算每个 \(X_E U_E\) 时，早腿可成为新槽或消去一条相反动量的旧槽，每种配对乘 \(1/q_i\)。每个未配对早槽对 W 贡献一个标记。对所有将此词映到规范词的旋转平均，在相同动量的出现位置之间均分其标记，记每槽系数为 \(w_{H,x}^{\rm early}\)。被配对的早槽不能再取导。
\[
 m_{H,x}=z_H+g_H-w_{H,x}^{\rm early},\qquad
 \|M\|_\gamma^2=\sum_H w_H\sum_{x\in H}q_x m_{H,x}^2 .
\]
固定 x 的定向导数系数是 \(n_x m_{H,x}/o_H\)。删掉该槽后方差中的阶乘减少 \(n_x\) 倍，协方差增加 \(q_x\) 倍，故得到逐位置求和。反向由余词的总动量唯一决定所删方向。梯度子空间投影即把各槽替换成同一值 \(\bar m_H=\sum_x q_xm_{H,x}/\lambda_H\)。下列仅是向量二范的正交分解，不把垂直部分的物理平均设为零。

|六至八阶量|[浮点筛查](gradient.json)|
|---|---:|
|\(\|\nabla Z\|\)|59.602951|
|\(\|\nabla G-W\|\)|64.240761|
|以上两向量夹角余弦|−.945951|
|\(\|\nabla(Z+G)\|\)|9.602942|
|\(\|M\|\)|20.866430|
|M 的梯度投影范|2.362588|
|M 的正交余项范|20.732247|

[原始表](gradient.json)每行按次数给出 \(G^2,|\nabla Z|^2,|\nabla G|^2,|\nabla(Z+G)|^2,|W|^2,|M|^2,|\nabla G-W|^2,\nabla Z\cdot(\nabla G-W)\) 的高斯平均，末两项为正交分量的平方范。[独立不带标记展开](combine.json)核对 G。[旧静态试探对照](correlation.json)仅用于定位同词支撑。[单独 d 组](d.json)把活跃部分的末次力先按不对称张量估计，尚未乘早腿就给出 2152 的价格，解释了改用共同方向的原因。

[纯升阶初筛](raised.json)按[单腿频率卷积](../density_signed_check/sharp.py)计算。对 n 阶标记词删一槽、产生 j 条新腿，输出 \(m=n+j-1\)。忽略最后的正交对称化，每槽能量 \(w_H q_xm_{H,x}^2\) 乘
\[
 {m\choose j}j!\sum_{\sum A=x}^{\rm ordered}
 \frac{b_j(A)^2}{(\lambda_H-q_x+\lambda_A)\prod_{i\in A}q_i}.
\]
表中列为 M、只含曝光、只含静态及错误省去 W 的对照，每列按向量范、二次与三次纯升阶负范排列。尚需混合项和真实稳态密度约束。

## 复算和边界

[全阶输入](../density_all_pre/REPORT.md)的 cache_end.py 默认保留系统临时目录下 tirg-pre-d3 的中间量。另需[原静态工作区](../density_union/REPORT.md)中的 source6..8、signed7 和 signed8。--single 复算辅助的 d 组。二进制哈希对应本次使用的工具链，核心整数核验见各自证明。

~~~powershell
python -B -X utf8 goal03_dynamic/density_all_pre/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_full_gamma/solve.py
python -B -X utf8 goal03_dynamic/density_full_gamma/compare.py
python -B -X utf8 goal03_dynamic/density_pre_exact/times.py
python -B -X utf8 goal03_dynamic/density_pre_exact/solve.py
python -B -X utf8 goal03_dynamic/density_pre_exact/transfer.py
python -B -X utf8 goal03_dynamic/density_full_mark/verify.py
python -B -X utf8 goal03_dynamic/density_full_mark/verify.py --work $m6 --single
python -B -X utf8 goal03_dynamic/density_reverse_mass/check.py
~~~

[反向漂移的直接标量界](../density_reverse_mass/PROOF.md)为 777.647，固定该形式后必要费用至少 84.33。此障碍不排除带方向的估计。全表未增抽样，未用确认集。截断仍缺有标记的真实传播，初态为连续稳态，未支付 Gibbs 准备和 MH 步差。微单位属于 \(10^6 E O_\Sigma/h^2\)，没有转换为 KL，未重开，Gate D 未通过。
