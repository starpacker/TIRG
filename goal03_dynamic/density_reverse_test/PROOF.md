# 三壳反向标记的导数对偶

固定三维连续稳态上，直接测试反向标记时，可以只用传播函数的高斯二范和一阶导数二范。短时最坏的 $t^{-1/2}$ 因子可积。本次两种拆分在已有的四槽和至少五槽范数表上都更贵，因此保留[原混合范数价格](../density_mark_center/PROOF.md)。这里没有改变标记、时序或相机，也没有使用新轨迹。

## 1　结论和约定

用[原实场 Fourier 归一](../density_form/PROOF.md)，$K_i=9|i|^2,\ q_i=K_i+2.974,\ Y=X-.824e_0$。$\gamma$ 为 Y 的中心比较高斯，$r=d\mu/d\gamma$，$D=B+QY$，$D^-r=2\nabla r-Dr$。OU 正算子记 H，以下范数与内积用 $\gamma$。取 $f_i$ 为动量 i 的测试，用复内积和输出 i 配对。若用普通乘积，则把测试动量取负。在每个壳只选一个代表，$n_i=6,24,12$ 和 $K_i=9,45,18$ 配对。令
\[
 A_i=\|f_i\|,\quad B_i=\|\nabla f_i\|=\|H^{1/2} f_i\|,\quad
 C_i=\|\nabla^2 f_i\|_{\rm HS,2}\le\|H f_i\| .
\]
末项由 Hermite 词频率平方去掉同一腿重复取导的正项得到。取 $\xi_i=4K_i/q_i^2$。由[三壳证书](../density_mark_center/camera_checked.json)令 $N=1.7488707040416346$。两条可独立使用的估计皆为
\[
 \left|\sum_i\langle f_i,rD_i^-\rangle\right|
 \le 2\sqrt{N\sum_i A_i^2/(n_i\xi_i)}+\sum_i(a_i A_i+b_i B_i+c_i C_i).       \tag{1}
\]
下表只作显示，计算时应取 [checked.json](checked.json) 的上舍入数。

|K|半阶 $a_i$|半阶 $b_i$|半阶 $c_i$|常序 $a_i$|常序 $b_i$|常序 $c_i$|
|---|---:|---:|---:|---:|---:|---:|
|9|2.448868|.596889|0|.766051|.529221|.103682|
|45|1.320223|.318380|0|.517877|.232586|.033514|
|18|1.797827|.439012|0|.657590|.374349|.066085|

理由是 $rD^-=2(\nabla r-Ur)+(2U-D)r$。第一项直接以三壳 N 估计，同壳所有带符号轴置换方向有相同二范。$U$ 是[原二次流](../density_current_check/PROOF.md)。以下估计第二项。沿用[方差上端](../density_mark_center/mass_checked.json) $\sigma^2\le.1807880010842570$ 和[零权 J](../density_small_k/checked.json)，得
\[
 Z=\gamma r^2\le1+\sigma^2,\qquad
 E=\gamma|\nabla r|^2\le5.251417394241615+144\sigma^2-2.88 .
\]

## 2　共用的二次乘法

设 $a_j=\partial_{Y_j}$，$a_j^*=q_jY_j-a_{-j}$，$[a_j,a_l^*]=q_j\delta_{jl}$，$Y_j=(a_j^*+a_{-j})/q_j$。对于 $j+l=i\ne0$，
\[
 L_{jl}=\frac{2[q_j(q_j-q_i)+q_l(q_l-q_i)]}{50(q_i+q_j+q_l)}
 -\frac{K_j+K_l-K_i}{100}.
\]
这是 $2U_i-.02(|\nabla_s X|^2)_i$ 的有序核。记 $T_{jl}=L_{jl}/(q_jq_l)$，不满足动量则置零，$M=\sum T_{jl}^2 q_l$，$P=\max |T_{jl}|$。有
\[
 |\langle f_i,\sum L_{jl}Y_jY_l r\rangle|
 \le \sqrt{E M}\,A_i + (4P\sqrt E+\sqrt{Z M})B_i .                        \tag{2}
\]
两腿常序展开后各把一腿放在 r、另一腿放在 f。两个相同类型的混合项分别以 $P\sqrt E B_i$ 估计。若 r 一侧是创造，$\|a_j^* r\|^2=\|a_j r\|^2+q_j Z$，用平方根次可加与 Cauchy，得 $(P\sqrt E+\sqrt{ZM})B_i$。另一端创造的同理给 $P\sqrt E B_i+\sqrt{EM}A_i$。逐行逐列至多一项是 $j+l=i$ 的直接结果。分部可先以 Hermite 多项式测试，再以图范数稠密性延拓。真实密度有原稳态尾界，故多项式乘 r 均属二范。

## 3　只用半阶导数

写 $g$ 为[原四阶有理试探](../density_adjoint4/PROOF.md)，$e=r-g$，$R=L_\gamma^*g$，$S(X)=1.974-X^2/6$，空间平均用 $\int$。剩余被动力是 $P_i=(S(X)X)_i$。先对 e 建立
\[
 U_e=\gamma[e^2\int S(X)^2]\le3.758953520961.                              \tag{3}
\]
[新样条](offer.json) 沿用[补偿主动场](../density_compensate/REPORT.md)的原 Gram，仅在标量 Bernstein 系数增加 $2h (X^2-11.844)^2$，$h=.015$。对全部 f，
\[
 \gamma[(V+36h\int S^2) f^2]\le b\|f\|^2+\eta\mathcal E(f),
 \quad b\le48.616461314118,\quad\eta=.632310375 .
\]
[check.py](check.py) 逐段、逐壳和无穷两尾重新做有理核验。
令 $k=.357,\ d=144k-43.27802432937124,\ \alpha=(1-\eta)/k-1$，$D_\alpha$ 表示[质量证明](../density_mark_center/PROOF.md)的谱矩阵。由 $\gamma eR=\mathcal E(e)-\gamma V e^2$ 及 $e_0=0$，
\[
 36h U_e+(144k-b)\|e\|^2\le\gamma eR-k\langle e,D_\alpha e\rangle .
\]
原[有符号源](../density_mark_center/mass.json)是 $R+2d(g-1)$ 加常数，故右端至多 $C/(4k)-2d\langle e,g-1\rangle$，其中 C 取[逆矩阵核验](../density_mark_center/mass_checked.json)的 total。配方再得
$36h U_e\le C/(4k)+d^2\|g-1\|^2/(144k-b)$，即 (3)。这一步使用了原 7959 个真实稳态约束，并未假定四阶闭合。

把代表 $f_i$ 作带符号轴置换，给每个同壳方向 j 取一个对应的 $f_j$。保留频率，用
$\Phi(x)=n_i^{-1}\sum_{j\sim i} f_j\exp(\mathrm i j\cdot x)$。空间坐标取原无量纲周期坐标。则 $\langle f_i,eP_i\rangle=\gamma e\int S(X)X\bar\Phi$。相异动量正交给每个空间点 $\|\Phi\|=A_i/\sqrt{n_i}$。设
\[
 s=\sum_j q_j^{-1},\qquad
 t_i=\max_p\sum_{\substack{j\sim i\\ j-p\in{\rm ball}}}q_{j-p}^{-2}.
\]
点值 $Y(x)$ 的消灭部分为 $\mathcal A=\sum_j e^{-\mathrm i j\cdot x}a_j/q_j$。在同一剩余动量 $p=j-l$ 上，按 $q_l^{-1}$ 用 Cauchy，其余 p 正交，所以 $\|\mathcal A\Phi\|^2\le t_i B_i^2/n_i$。创造部分平方范需再加 $s\|\Phi\|^2$。结合 (3)，
\[
 |\langle f_i,eP_i\rangle|
 \le\sqrt{U_e/n_i}\left[(.824+\sqrt s) A_i+2\sqrt{t_i}B_i\right].
\]
试探部分另收 $\|gP_i\|A_i$。加式 (2) 得半阶行。

### 试探和单壳的精确乘积

[center.py](center.py) 独立计算 $\|gP_i\|^2$，不展开七阶全表。对 $u,v$ 两个形式变量，取空间点 0 和 x，$C(x)=\sum_j e^{\mathrm i j\cdot x}/q_j$。高斯指数平移给
\[
 \gamma[g^2:e^{uY(0)}::e^{vY(x)}:]
 =e^{uv C(x)}\gamma[g(Y+w)^2],\qquad
 w_j=(u+v e^{-\mathrm i j\cdot x})/q_j .
\]
非零输出的 $P_i$ 按一点 Wick 多项式写，有序系数为 $1.974-(.824^2+s)/2,-.412,-1/6$，对应阶数 1、2、3。取上式 $u^A v^B$ 项，乘 $A!B!$ 和两边相应系数，再取空间频率 i 即得。常数的频率贡献为零。

记 $G_H$ 是原有向系数，$m_H=\prod n_j(H)!$，$c_H=\prod q_j^{-1}$。平移后剩余 I 的有向系数为 $\sum_H G_{I+H}\prod_{j\in H}w_j/m_H$，故右边高斯平方把 I 和 $-I$ 配对，乘 $c_I/m_I$。先对目标壳取平均，即可让剩余 I 的代表带轨道大小。共 3536 个剩余代表。程序用公共整数分母，另核对只留两个试探常数时与普通二、三腿卷积一致。[结果](center.json)在三个壳分别给 .275722、.204003、.251585 的二范上界。

## 4　常序方案

将被动力也作 Wick 展开。一次系数的绝对值记作 d。$Y_i$ 的两项给
$d[(\sqrt{Z/q_i}+\sqrt{E/n_i}/q_i) A_i+\sigma B_i/q_i]$。这里把 r 的常数与 $a_i f_i$ 配对时，移回创造算符给 $\sqrt{q_i}A_i$。二次有序系数为 $-.412$，另用一次 (2)。对三次项，记
\[
 T_{abc}=\frac{{\bf1}_{a+b+c=i}}{6q_aq_bq_c},\
 R_0=\sum T_{abc}^2 q_b q_c,\
 V_0=\sum T_{abc}^2 q_a,\
 G_0=\sum T_{abc}^2 q_a q_b q_c,\
 U_0=\max_c\sum_{a,b}T_{abc}^2q_b,\
 M_0=\max_a\sum_{b,c}T_{abc}^2 .
\]
其对偶上端为
\[
 (\sqrt{2ER_0}+\sqrt{6G_0}) A_i+
 5\sqrt{EU_0}B_i+(8\sqrt{EM_0}+\sigma\sqrt{V_0})C_i .                          \tag{4}
\]
三次常序按消灭腿数 $3,2,1,0$ 分类，重数为 $1,3,3,1$。前三类在 r 上保留一根消灭腿，余下两腿放到 f 上。对固定 a 的两腿算子 $F_a$：
* 两个创造时，$\sum_a\|F_a f\|^2\le 2 R_0 A_i^2+4U_0B_i^2+M_0 C_i^2$。将其平方常序化，双、单、无收缩分别给三项。无收缩以固定 a 的核二范估计，因 $b+c$ 决定 a，每个二阶导数对只用一次。
* 一个创造一个消灭时，$\sum_a\|F_a f\|^2\le U_0 B_i^2+M_0 C_i^2$。无收缩交叉的系数是 $T_{abc}T_{ade}$，两个 Hessian 分量指标为 $(-d,c),(-b,e)$。先取两分量平方的算术平均。固定 d,c 后，按 a 对核乘积作 Cauchy，b 和 e 各由守恒确定，得 $M_0$。
* 两个消灭时仅留 $M_0 C_i^2$。

最后一类对 r 的常数项直接用三阶 Wick 范 $\sqrt{6G_0}$。非常数项保留一根创造腿，余下两个消灭放在 f 上。以固定 a 的核平方和为权，创造比消灭额外的平方为 $q_a\sigma^2$，由同一动量分箱得到 $(\sqrt{EM_0}+\sigma\sqrt{V_0}) C_i$。取各项平方根的次可加上包即 (4)。这里二阶是 Hessian 成本，若仅有 OU 图范数可以再放大为 $\|Hf_i\|$。

## 5　时间可积性与量级

对无新读数的一段 $u=P_t f$，沿用[原全场标量形式](../density_compensate/REPORT.md)的 $b_0=43.27802432937124,\ c=1-.632310375$。由[物理强收缩](../burn_plus/PROOF.md)的 $JB+(JB)^\top\preceq-2I$，微分后逐分量应用同一标量形式，得
\[
 \tfrac12(A^2)'\le b_0 A^2-cB^2,\qquad
 \tfrac12(B^2)'\le(b_0-1)B^2-cC^2.
\]
对多项式终端，有限时的流导数由变分方程给出。一阶由强收缩有界，更高阶逐次积分多项式漂移导数与低阶流导数的乘积，结合原径向矩估计得到多项式增长。故上述分部可用空间截断再取极限，跨读数时须更新终端及梯度，不能直接穿过乘子。对一般二范终端的首个估计可由稠密性和弱下半连续性延拓。特别地
\[
 B(t)\le \frac{e^{b_0t}}{\sqrt{2ct}} A(0),\qquad
 \int_0^\ell e^{-2b_0t} C(t)^2dt\le B(0)^2/(2c) .
\]
前式从 $e^{-2b_0t}B(t)^2$ 非增并代入第一式得。于是半阶对有界时核可积，Hessian 行若有终端梯度可用 Cauchy 时间积分。只用二范终端时，这个推导并未给 Hessian 的可积上端。

[screen.py](screen.py) 对同一上游 $A_i$ 数值作代价对照，见[screens.json](screens.json)。至少五个普通均匀槽和四槽十点试算的旧混合费分别为 .734523、1.111364。即使省略式 (1) 里全部导数支出，半阶两行仍约 2.51711 和 2.94208，常序两行约 1.54195 和 1.79708。这里省略只为检查这两个估计式在**相同 A 上包**下是否值得继续积分，省略后的数不能当成历史上界。单独的两倍 N 对偶就已超过旧混合费。这个诊断没有排除保留反向各项联合符号的方案。四槽读出继续受上游浮点积分限制，没有完成相关截断、取整和时间积分误差。没有新的确认集、物理初态、时间步或 Gate D 结论。

## 复算

仓库根目录执行以下三个命令。核心估计均为整数或有理数证明，最后一条只比较上游报告的量级。首行需要原四阶试探文件。第二行直接核验已存样条，候选优化器不参与。

~~~powershell
python -B -X utf8 goal03_dynamic/density_reverse_test/center.py
python -B -X utf8 goal03_dynamic/density_reverse_test/check.py
python -B -X utf8 goal03_dynamic/density_reverse_test/screen.py
~~~
