# 异壳功率的平稳有向相关

原相机中不同壳的功率可以在稳态传递时间方向。平移、反演及平稳方程允许这项响应。在原有限三维盒的固定驱动下，零时滞斜率中的显式曲率项已能单独定正。全斜率及有限帧距的符号仍待核验。

本页用连续稳态 \(X\sim\mu\) 及原噪声。\(a=(1,0,0),d=(1,1,0),c=(1,2,0),e=(2,1,0)\)。A 使用 a,d,c，B 的第三腿为 \(-e\)，功率与 e 一致。数值均按 \(10^6\) 倍的斜率标记。没有校正启动或离散步长，不据此推断指数或 Gate D。

## 一　平稳性和选择规则

取异壳模 \(i,j\)，\(A=|X_i|^2-q_i^{-1}, C=|X_j|^2-q_j^{-1}\)，\(q_i=2.974+K_i,\ K_i=9|i|^2\)。定义
\[
 J_{ij}(t)=E_\mu[A(X_0)C(X_t)-C(X_0)A(X_t)] .
\]
平稳性使任意常数中心化不影响期望。独立读出噪声分模分帧积分后只增常数，原增益校正后的两帧统计量保持均值。这个统计量不需要 \(a+c=2d\)。反演、平移均保持每个功率。两个不同壳不能由立方变换互换。对同壳中确有互换对称的模，交换再取负会迫使 J 为零。对 A 的三对，功率相位已消去，场反号仅要求驱动响应为偶函数。

原 [03R](../../goal03r/REPORT.md) 的主见证为非共轭四腿；[启动端点](../../goal03r3/REPORT.md) 的单腿功率均值差在稳态必为零。[旧二矩相关](../../goal03r3/orthogonal/readout/PROOF.md) 在被动比较律中使用功率相关来估计噪声。此次对原报告及研究记录的关键词检索没有定位到同一异壳交叉差的有限驱动定号证书。此为项目内检索范围的说明。

写 \(D=B+Q(X-.824e_0)\)，\(D_A=D\cdot\nabla A,D_C=D\cdot\nabla C\)，\(v=B-\nabla\log\mu\)。\(\nabla A\cdot\nabla C=0\)，由 \(LA=-2q_i A+D_A\) 和 \(\mu L(AC)=0\) 得
\[
 J'_{ij}(0)=\frac{2\mu[q_i A D_C-q_j C D_A]}{q_i+q_j}
           =\mu v\cdot p,\qquad
 p=\frac{2(q_i A\nabla C-q_j C\nabla A)}{q_i+q_j}.
\]
第二式同时使用 \(\delta_\gamma p=0\)，即 \(\gamma\) 下的负散度为零。取 \(\gamma=N(.824e_0,Q^{-1})\)，\(r=d\mu/d\gamma\)，则 \(\mu p\cdot\nabla\log r=0\)。所有分部按[原密度尾性](../density_form/PROOF.md)和[原 Hodge 分部](../hodge_force/PROOF.md)进行。平稳方程只给两项之和的约束。

## 二　不强制为零的代数校验

在形式生成元 \(L_0+\eta D\cdot\nabla\) 中，零阶为平移不变高斯，\(\eta\) 同时缩放比较律与真实漂移的全部差，不是裸驱动。取 \(\gamma r_1=0\) 及 \((-L_0) r_1=\delta_\gamma D\)。有 \(\nabla r_1=D-U\)，U 为[二阶 Wick 流](../hodge_force/PROOF.md)。一阶系数 \(\gamma p\cdot D\) 为零，二阶为 \(\gamma r_1 p\cdot U\)，因 \(r_1\nabla r_1\) 是梯度。真响应的形式系数并不要求假设展开收敛。

对 \(m=2.974\) 定义
\[
 u(k,0)=\frac{-.02 K_k m}{2K_k+3m},\qquad
 F(i,j,l)=-.412+.01(K_i+K_j+K_l)-.02\frac{\sum_{z=i,j,l}q_zK_z}{q_i+q_j+q_l}.
\]
有
\[
 [\eta^2]J'_{ij}(0)=
 \frac{16}{q_iq_j(q_i+q_j)}
 \left[-.412\frac{u(j,0)-u(i,0)}{m}
 +\sum_{\substack{l=j\pm i\\|l|\le3}}\frac{.02(K_i-K_j)F(i,j,l)}{q_l}\right].
\]
具体地，\(A\,U\cdot\nabla C\) 的五条腿须收缩一对才能和 \(r_1\) 的三阶核配对。\(X_{-j}\) 与 \(U_j\) 自身收缩留下零模，给 \(8u(j,0)F(i,-i,0)/(q_i^2q_j m)\)。或 A 中一腿与 \(U_j\) 收缩，给 \(\sum_{l=j\pm i}8u(j-l,l) F(i,j,l)/(q_i^2 q_j q_l)\)。系数包含共轭和，u 的两腿对称。互换 i、j 后，三元组内两种 u 之差为 \(.02(K_i-K_j)\)，零模项用 \(F(i,-i,0)=-.412-u(i,0)\)。在本页实测各对中两个 A 腿不能同时被收缩。公式给非零的二阶值，排除了由这些对称和逐阶平稳方程推出恒零的可能，未由此确定 \(\eta=1\) 的值。

[verify.py](verify.py) 另把原 D 对 A、C 的四个槽分别求导并保留所有 Wick 接触。按 \(\gamma r_1:Y_H:\) 直接求和，三阶系数是 \(2F/\prod_{z\in H}q_z\)，四阶是 \(-1/\prod q_z\)，一、二阶用原漂移的常数、线性核除以相应 q 乘积。全分数复算与上式精确相等，并与原 \(L(AC)\) 列的非 OU 部分逐项核对。

## 三　原生成元低阶筛查

[static.py](static.py) 对原固定驱动不作弱驱动近似。取[原低阶算子](../density_patch/PROOF.md) 的 Wick 轨道表，保留 1 至 n 阶，求投影平稳方程的伴随解，常数为 1。另对五阶求原方程控制，常数结果相互核对。下表是[未付截断误差的浮点诊断](screen.json)。de 与 dc 的轨道相同。

|腿|形式二阶|三阶闭合|四阶闭合|五阶闭合|未处理六阶源负一阶范|
|---|---:|---:|---:|---:|---:|
|ac|3.9271|2.7415|1.4216|2.1828|69.64|
|ad|12.7509|9.8247|7.0446|8.9204|188.65|
|dc|3.6965|3.1884|2.8308|2.9963|41.63|
|ae|5.9723|4.6469|3.3239|4.0954|70.28|

前三个截断中心同号不够保证原稳态响应同号。只要把六阶余项按全局密度梯度估价，费用已远大于中心。

## 四　只对曲率项的确定性定价

对任意多项式一形式 s，定义 \(K=(H_\gamma^{(2)})^{-1}ds\)，其中 \(H_\gamma^{(2)}\) 是高斯二形式 Laplacian。高斯 Hodge 分解给 \(s=\nabla f+\delta_\gamma K\)。\(\mu v\cdot\nabla f=0,\ dv=dB\) 以及 \(\nabla\log r=D-v\) 给出
\[
 \mu v\cdot s
 =\mu\langle K,dB+(D-v)\wedge v\rangle
 =\mu\langle K,dB\rangle+\mu v\cdot\iota_D K .
\]
二形式范只数一次无序对。截止内 \(v\wedge v=0\)，不额外要求未知高阶速度矩。

取 \(s=p\) 得 \(K_0=dA\wedge dC/(q_i+q_j)\)。故
\[
 \langle K_0,dB\rangle=
 \frac{.04(K_i-K_j)}{q_i+q_j}
 \sum_{\substack{u=\pm i,\ w=\pm j\\|u+w|\le3}}
 X_u X_w X_{-u-w}.
\]
在这里的实际模对，三元组为三个非零动量，故普通积即 Wick 积。[curvature.py](curvature.py) 对这个三阶源用 11592 列[精确压缩算子及全部升阶余项](../density_patch/PROOF.md)，以 \(10^{28}\) 网格舍入试探系数。低阶常数及残差用完整整数生成元重算，六七阶升阶用原算子上界，最后以[能量上端](../density_high/summary.json) \(154.964218\) 内的原数值乘负范平方再开根。GMRES 只提议方向，尚未验证的浮点结果未进入正式价格。[曲率回执](curve.json) 给

|腿|\(10^6\mu\langle K_0,dB\rangle\)|
|---|---|
|ac|[1.35801126,1.79144747]|
|ad|[4.08420948,6.45280656]|
|dc、de|[1.41943089,1.88771265]|
|ae|[2.17670695,2.89482022]|

保留原能量条件。该符号只属于曲率分项，不能单独作为 J 的物理判决。

## 五　ad 的第二个二形式

令 \(P_0=\iota_DK_0,\ K_1=(H_\gamma^{(2)})^{-1}dP_0,\ P_1=\iota_D K_1\)。精确地
\[
 J'_{ad}(0)=\mu\langle K_0+K_1,dB\rangle+\mu P_1\cdot v .
\]
第一项是至多五阶的显式静态源。P₁ 的常数项是梯度，一次项由平移对称在动量基中对角，反演使其乘子实且偶，故也是梯度。下文 \(P_1^\circ\) 指去除这两阶后的向量。真实 \(\mu P_1^\circ\cdot v\) 保持不变。对 \(U\) 及 \(g=\iota_{D-U}H\) 则要用同一个 \(P_1^\circ\) 分解。

[second.py](second.py) 先对可见功率对按立方群等权平均。每次换入一条 \(D_i\)，保留其与另外两条原腿的内部收缩。若输出 j 上无序 Wick 词 R 的系数为 x，选其中一个导数腿 a，留下 I。其 \(K_1\) 贡献为在 \((a,-j)\) 加 \(x/(q_j+\sum_R q)\)，转置项减去同量，在相同的 I 先带号合并。重复动量按原位置数计。与 dB 的收缩把未配场腿 \(a-j\) 乘 \(.04(K_a-K_j)\)，保留该腿与 I 内一腿的配对。此处转置已由二形式内积的半因子抵消。按形式二阶再核对 \(\gamma r_1\langle K_0,dB\rangle+\gamma\langle K_1,dB\rangle=12.7509380566\) 微。

构造 \(P_1\) 时，把 \(K_1\) 中的 I 按位置拆成保留槽 G 和接触槽 C。对 n 次 \(D_a\)，\(l=|C|\) 次接触贡献为
\[
 (n)_l\left(\prod_{x\in C}q_x^{-1}\right) d_n(a;-C,V) :Y_{G,V}:,\qquad
 \sum V=j-\sum G .
\]
这里 V 为新增有序腿。只剩 0、1 条 V 时直接重排。剩 2 条时同一个 G 上的系数只依赖 \(\sum_V q\) 的仿射函数，含三次力一次收缩。剩 3 条时新核为常数。这样保留同一输出、同一动量和同一 G 上的符号。再将每个输出 j 在多个轨道副本的贡献乘该轨道大小。

[anchor.py](anchor.py) 和 [wedge_low.c](wedge_low.c) 对 \(P_1^\circ\cdot U\) 枚举两个 U 腿与旧词的全部 0、1、2 次配对，每对都付 \(1/q\)。只在最终结果上保留 0 至 5 阶，聚合为原规范轨道。另用 [sym.py](sym.py) 和 [symmetric.c](symmetric.c) 将全部 2 至 7 阶 \(P_1^\circ\) 按同一输出 j 的有序重排词求和。桶号是逐腿固定整数标签之和的余数，置换不改桶，哈希中的不同词按完整 7 位槽编码区分。平方计 \(\prod n_i!/\prod q_i\)。对 g 的交叉直接使用[原有序核](../hodge_force/PROOF.md)乘阶乘，给高斯常数项。

[浮点筛查](ad.json) 给五阶投影下 \(\langle K_0+K_1,dB\rangle\) 的中心 11.48460，\(P_1^\circ\cdot U\) 低阶回代 −.56321，\(-\gamma P_1^\circ\cdot g/2\) 为 −.20348，合计 10.71792 微。未作完全重排时，同动量的高斯二范上包约 184.03；全部重排后数值为 126.45。把[真实余速球](../density_prefix/tail.json)的半径乘这个高斯数仅给 4.98 微的量级参考。该不等式需要的是物理二范。以下费用都还没付清。

- 已保留低阶源的生成元升阶和浮点误差。
- \(P_1^\circ\cdot U\) 的六至九阶及 \((\mu-\gamma)P_1^\circ\cdot g\)。
- 由高斯向真实稳态的 \(P_1^\circ\) 二范转移及余速。
- 零时滞斜率向有限曝光时间传播。

## 复算

从仓库根运行。第一行核验形式代数和静态筛查，第二行逐项重算独立曲率上包。第三行重算 ad 的第二二形式筛查，需可用的 C 编译器。Windows 默认使用项目原临时 Zig。这里的原生算子只作数值诊断。全部复算只读仓库输入和已存结果，无新样本或确认读取。

~~~powershell
python -B -X utf8 goal03_dynamic/density_power_current/verify.py
python -B -X utf8 goal03_dynamic/density_power_current/curvature.py
python -B -X utf8 goal03_dynamic/density_power_current/verify.py --hodge
~~~
