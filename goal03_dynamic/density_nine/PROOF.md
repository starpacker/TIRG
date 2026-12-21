# 曝光期内九次五零模的真实传播

在原三维连续主动稳态下，三次漂移差插入、普通总次数九、恰五个中心零模的完整曝光内扇区满足
\[
 |10^6J_{9,5}|\le1.514817474 .
\]
与先前的十次六零模 \(J_{10,6}\) 同时定价得到
\[
 -2.233706667\le10^6(J_{9,5}+J_{10,6})\le2.232711646 .
\]
两者均未定号。单位及符号按[原始传播展开](../../goal03_sigma/PROPAGATION.md)的
\(F=E O_\Sigma/h^2,\ h=.004\) 和 [J6](../six/PROOF.md)。
仅含最早非空曝光至最晚观测时刻的切点。没有加入任何准备段、九次的其他扇区、
十次五零模或总次数八的项。合并区间要替换其中两项的旧费，不能重复扣除。
这里的普通次数在抽取中心零模幂后才作 Wick 展开。

## 1　九次项的唯一树型及有理权

四个外槽依次为 \(a=(1,0,0), c=(1,2,0),d=(-1,-1,0),d\)。
取 [60 个冻结词](../../goal03_sigma/propagation.py) 的 \((\tau,w_\tau)\)，
\(\min\tau=0\)。令 \(Y=X_0-\beta,\ \beta=.824,\ m=2.974,\ q_i=9|i|^2+m\)。
每次漂移差的一阶导数最多增加二次，OU 缩并减少二次。
从四到九恰为两次三次力及一次二次力，且无 OU 缩并。
每棵外根因动量守恒至少要有一个非零叶。只有四个非零叶时，每棵树的唯一非零叶
保留原动量。任一零动量子树的叶都只能是零模。主动二次力中的梯度乘积至少需要
两个非零输入，故在这一步贡献为零。切点以前保留原相互作用真实过程。

固定切点 \(x\in[0,\max\tau)\)，总历时单位为帧，令
\[
 L_i=(\tau_i-x)_+,\quad n=\#\{i:L_i>0\},\qquad
 A_l(L)=\frac{1-e^{-lmhL}}{lmh},\qquad S_l=\sum_i A_l(L_i),
\]
\[
 T_{lr}(L)=\int_0^L e^{-lmhs} A_r(s)\,ds
       =\frac{A_l(L)-A_{l+r}(L)}{rmh},\qquad
 B=\frac{S_2^2}{8}+\frac1{12}\sum_i A_2(L_i)^2,
\]
\[
 W=\frac{S_1S_2}2+\sum_i\left(\frac{T_{12}(L_i)}6+\frac{T_{21}(L_i)}2\right).
\]
则
\[
 \boxed{\quad k_\tau(x)=
 -h\beta w_\tau e^{-h\sum_i q_i L_i}\left((n+2)B+\frac{n+1}{2}W\right).\quad}       \tag{1}
\]
此核乘
\(\operatorname{Re}E_\mu[Y(hx)^5\prod_i X_i(h\min(x,\tau_i))]\)，对 x 积分及对全部词求和给 \(J_{9,5}\)。

证明中，把新增零腿数为 \(l=1,2\) 的操作分别称为一、二。作用于一个非零槽的系数
\(b_1=-\beta,\ b_2=-1/2\) 来自 \(-\beta Y X_i-Y^2X_i/2\)，
作用于一条零腿的系数 \(z_1=-\beta/2,\ z_2=-1/6\) 来自
\(-\beta Y^2/2-Y^3/6\)。这些系数均使用有序卷积重数。
若切点操作为一，两个较晚操作均为二，非零槽间的两次操作贡献 \(S_2^2/8\)，
命中新生成的两条零腿贡献 \(\sum A_2^2/12\)，故得到 B。
此时切点系数 \(n b_1+4z_1=-\beta(n+2)\)。
若切点操作为二，较晚两次分别为一、二。分别作用非零槽时两种时间序拼成矩形，
给 \(\beta S_1S_2/2\)。作用于第一步生成的零腿时，
一后接二给 \(b_1z_2=\beta/6\)，二后接一给 \(2b_2z_1=\beta/2\)。
这里按从晚到早的操作顺序叙述。故两次较晚操作给 \(\beta W\)，切点操作为
\(n b_2+3z_2=-(n+1)/2\)。最后乘 \(h^3/h^2\) 即 (1)。

[kernel9.py](kernel9.py) 的 direct 独立保留三个操作的排列，不用 B、W。
对从晚到早 \((l,r,p)\) 取 \((1,2,2),(2,1,2),(2,2,1)\)，每个槽对 \((i,j)\) 收
\[
 b_l(b_r+1_{i=j}l z_r)\,[n b_p+(l+r) z_p]\!
 \int_{\substack{0<t<s<L_i\\ t<L_j}}e^{-mh(ls+rt)}\,dt\,ds .
\]
若 \(L_i\le L_j\) 即 \(T_{lr}(L_i)\)，否则用矩形减去 \(T_{rl}(L_j)\)。
按格右端的剩余距离展开，再变回左端坐标。对全部 168 个词与格的组合，
在 \(u^k\exp[(a+b u)/250000]\) 的有理系数上逐项相等。

## 2　真实反推和正推

按[真实反向等式](../six/PROOF.md)，在 \(0\le y\le x\) 保留
\(r_j=\min(x,\max(y,\tau_j))\)，
\(E_\tau(y)=\exp[-h\sum_j q_j(y-\tau_j)_+]\)。设
\(D=B_{\rm phys}+Q(X-\beta e_0)\)，\(Q=\operatorname{diag}(q_i)\)，
\(v=B_{\rm phys}-\nabla\log\mu,\ D_i^-=D_i-2v_i\)。则 (1) 下的物理相关精确变为
\[
 E_\tau(x)\mu[Y^5X_aX_cX_d^2]+h\int_0^x E_\tau(y)
 \sum_{i:\tau_i<y} E_\mu[D_i^-(X(hy))Y(hx)^5\prod_{j\ne i} X_j(hr_j)]\,dy .
\]
所有外动量互不相反，故没有移动腿的二阶缩并。
第一项总系数记 C。其余按标记和其余槽在早端、晚端或中间帧的位置合并，
按 60 个切点历史得到 84 个反推历史。对每类标记核检验分别积分与合并积分一致，
并核对全部标记的有符号积分乘各自 \(q_i\) 后总和等于 \(\sum\int k_\tau-C\)。
这些都是常数指数的有理系数恒等式。

对未来块只在精确 Duhamel 校正中使用 OU，照 [density_propagate 第 2 节](../density_propagate/PROOF.md)。
此处有
\[
 Y^5=:Y^5:+(10/m):Y^3:+(15/m^2):Y: .
\]
与 \(Y^6\) 的四个偶阶通道相加时，没有重复的 n。
令 \(A_t=\{j\ne i:r_j\ge t\}\)，
\(W_{A,n}=:Y^n:\prod_{j\in A}X_j,\quad \nu_{A,n}=nm+\sum_{j\in A}q_j\)。
从 x 至 y 分段传递，在 t 乘
\(\exp[-h(nm(x-t)+\sum_{j\ne i}q_j(r_j-t)_+)]\)。
在 y 得到同刻 \(\mu[D_i^- W_{\ne i,n}]\) 的系数 \(S_{i,n}\)。
在 \(y<t<x\) 余下的历史恰为
\[
 E_\mu\!\left[D_i^-(X(hy))\prod_{j:r_j<t}X_j(hr_j)\,
 (D\cdot\nabla W_{A_t,n})(X(ht))\right].
\]
系数核含 \(h\,dt\)，并已对 x 及允许的早端平移作积分。每一标记、每个 n
均逐 Laurent 系数检验 \(S_{i,n}+\sum\int \nu_{A_t,n}K_{i,n}=\sum\int K_i^{\rm reverse}\)。
不使用平衡性。所需的截断球极限由[同一稳态和半群证明](../density_propagate/PROOF.md)给出，
降低一个零模幂不增加矩条件。

[channels.json](channels.json) 以 \(10^{-6}\) 为单位记录 C 与 S 的外包，尚未乘 Wick 系数。
endpoint 的 9、6 分别对应 \(J_{9,5},J_{10,6}\)，
propagated 以千倍率和 n 标识。两个 d 的重数已合并。
\(10^6 C_9\simeq829.366301191674\) 只是同刻乘子的系数。
在同刻用高斯分部和真实稳态方程消去 \(D^-\)，令 \(W_n=W_{\rm all,n}\) 后所需静态多项式为
\[
 M=\sum_n c_n\left[
 \frac{C_{(n)}+\sum_i2q_i S_{i,n}}{\nu_{\rm all,n}}D\cdot\nabla W_n
 -\sum_i S_{i,n}D_i W_{\ne i,n}\right].
\]
\(C_{(n)}\) 按 n 奇偶取 9、6。高斯均值在九次项为零，因为
\(n\ge1\) 时未替换的 Wick 词至少有四条腿，新增漂移最多三条。
群平均后用 \(\min(\sigma\|M-\gamma M\|_2,\sqrt{\mathcal E}\|M-\gamma M\|_{-1})\)
控制，负范平方按各非空 Wick 轨道除以 OU 总频率。

## 3　共同费用和独立检查

[packet.json](packet.json) 与 [density_five/filter.py](../density_five/filter.py)
共用 32 阶 Bernstein 控制、\(10^{-28}\) 网格和同一早端时标。
每个标签是标记千倍率、已读的相对时刻与千倍率列表、末端格。
每个键 \((0,0,n,0)\) 表示无动量分裂、无相反对、Wick 阶 n。
数值是原物理单位，未乘 \(10^6 c_n\)。全部 588 个核的统一误差至多两个网格单位。
常数指数在 \([-5,0]\)，按 84 阶有理 Taylor 与 \(10^{-39}\) 向下取整控制。
变动指数满足 \(|b|/250000\le1/2\)，前因子幂为 0 或 1，按
\(32-k\) 阶 Taylor、余项 \(8(|b|/250000)^{33-k}/(33-k)!\)、
\(10^{-42}\) 的基变换截位及前乘系数取整共同外包。所有核先在同一标签内合并。

[charge.py](charge.py) 的精确 Gram 由 [response.py](../density_propagate/response.py)
的有序生成元替换核生成。对保持已读时刻多重集和标记的群平均，按 Wick 正交和
轨道长计算七列的每阶内积。每个非零项以 \(10^{-48}\) 向下取整。
对整数化的两列 x、y 及其误差 a、b 和下取整内积 g，
用 \(gxy+|xy|+(|g|+1)(a|y|+b|x|+ab)\) 向上包围，各自还原网格。
用 \((p-1)^d\) 对 d 阶 Gram 加权取根，再对 33 个控制点平均。
按 [density_five/price.py](../density_five/price.py) 对同刻已读块取精确圆高斯矩，
各时段使用[带动量真实半群估计](../density_propagate/PROOF.md)，Hölder 指数只用浮点提议。
对条件化的未来乘积 F 保留
\[
 \mu[D_i^- F]=\gamma[(\nabla r)_i F]-\gamma[r U_i F]-\mu[T_i F].
\]
三项分别用[密度梯度的联合壳界](../density_multiply/PROOF.md)、显式二次流高斯矩和
[余速球](../local_residual/PROOF.md)。费用如下，均按[144 谱界](../density_high/REPORT.md)与 \(10^{-6}\) 单位向上取整。

|包含项|静态误差|密度梯度|二次流|余速|
|---|---:|---:|---:|---:|
|九次五零模|.245031|.526609|.280037|.463143|
|十次六零模|.111333|.267042|.148141|.325669|
|两项共同|.341068|.765926|.410907|.715310|

[独立核验](audit9.py) 对原始 60 词的式 (1) 直接作 11 点确定性 Gauss 积分，
不用程序中的反向指数差商。对正推再直接积分原反向权。
[核验回执](audit.json) 的 337 个反向量与 1269 个正向量最大绝对误差分别低于
\(3.1\,10^{-41},2.6\,10^{-41}\)。另用固定实场的原有序卷积、Wick 递推
核对 57 个导数块，最大误差小于 \(7.4\,10^{-16}\)。
这些是程序交叉检查，严格外包使用上面的有理推导。

~~~powershell
python -B -X utf8 goal03_dynamic/density_nine/export.py
python -B -X utf8 goal03_dynamic/density_nine/charge.py
python -B -X utf8 goal03_dynamic/density_nine/audit9.py
~~~

程序默认只读重算。仅 --write 可以创建新回执，拒绝覆盖。
不新增辅助抽样，不计准备段，不访问确认集。初态为原连续真实稳态，
未引入积分步长，不控制原离散初态与步长之差。此结果不能给完整 A 或三维指数定号。
