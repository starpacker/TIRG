# 零模与非零模的投影耗散

对[同一比较扩散](PROOF.md)，零动量和非零动量方向的噪声不同。利用这一差异，在相同真实生成元和相同共同耦合上进一步压低高阶位移费用。以下上端不使用旧表的高斯秩事件，仍需要上游的协方差、比较操作和算子范数证书。

| p | $ (E s^p)^{1/p}$ | $E s^{p-2}T$ | $E s^{p-2}(T+.1s^2)$ | $E s^{p-2}(T+s^2)$ |
|---|---:|---:|---:|---:|
| 2 | .174035 | .053403 | .053841 | .060435 |
| 4 | .303714 | .008305 | .008751 | .013553 |
| 6 | .442332 | .006648 | .007069 | .011693 |
| 8 | .581944 | .010545 | .011348 | .020140 |
| 10 | .727284 | .030736 | .033639 | .062401 |
| 12 | .877780 | .145912 | .161140 | .314480 |
| 14 | 1.033632 | 1.046386 | 1.160308 | 2.371069 |

表中保留[最终投影回执](block.json)的上包。二阶纯场半径可另取 [第一节](PROOF.md) 的较小连续驻点值。不同构造的耦合不可视为同一耦合。

## 1　按位移方向给生成元定价

沿用 $\|W\|=s,\ T=W\cdot KW$。对 $p\ge2$ 取 $\alpha=1-2/p$、$t\ge0$，令 $D=(I+tK)^{-\alpha/2}$，
$A_t=E s^{p-2}(s^2+tT)$。幂函数凹性给

$$
 \|D^{-1}W\|^2\le s^2(1+tT/s^2)^\alpha .
$$

故[同步不等式](PROOF.md)中的噪声项至多为
$$
 A_t^\alpha L,\qquad
 L\ge\left\|\|N\|_{\rm HS}^2+(p-2)\|ND\|_{\rm op}^2\right\|_{L^{p/2}(\gamma)}.
$$
这一步依次使用逐点算子范数和 Hölder。$p=2$ 时 $A_t^0=1$，$s=0$ 的乘积按连续延拓处理。第 1 节的高斯尾项和常力项仍可用 $A_t$ 代替 $E s^p$，因为 $A_t\ge E s^p$。

给定 $\lambda\ge\eta t$，纯场半径的上包可直接由第 1 节的二次根式控制 $A_t^{1/p}$。混合矩的正参数为

$$
 a=\frac{\eta-\epsilon\lambda}{1-\epsilon t},\qquad
 b=\frac{\lambda-\eta t}{1-\epsilon t},
$$

仅用 $\epsilon t<1,\ a,b>0$。于是左侧为 $a A_t+b E s^{p-2}(T+\epsilon s^2)$。代入第 1 节的驻点式，将其中的 $B,\lambda$ 换成 $a,b$，$C$ 换为 $L+.1944D_p(H)/\beta$。

## 2　按壳分解的 Wick 图

写 $M=(I+N)^2-I$，$A=I+N\succeq .539 I$。对任意矩阵 J 都有 $NJ=(A+I)^{-1}MJ$。参照[原始 Wick 核](../stein/noise.py)，[gram.py](gram.py) 将按列壳分组的 $\|\widetilde M\Pi_k\|_{\rm HS}^2$ 表成零至四阶 Wick 多项式，$\widetilde M$ 为同一 $10^{-9}$ 网格的取整核。按输出减输入的动量 t 分组，二次腿依次为 $(i,-j), i-j=t$。对单个矩阵位置取绝对平方时，常数、一次和二次核的系数用原实 Fourier 约定，对第二份核的所有动量反号。两份均有一条高斯腿时有一次全收缩。一次乘二次的单收缩有二种，二次乘二次的单、双收缩分别有四、二种。程序在各组内用列壳限制的整数 Gram 矩阵累积这些贡献。组长不超过 123，每项绝对值不超过 $10^8$，故一次内积在带符号 64 位内。随后转换为 Python 整数。

把 d 阶无序腿多重集 I 的系数整数记作 $a_{d,I,k}$，已经合并同类项。定义 $G_{d,kl}=\sum_I a_{d,I,k}a_{d,I,l}\prod_j m_j(I)!$，$m_j$ 是重数。对非负壳权 w，合并后的有序核平方范数为
$$
 \frac{w^\top G_d w}{d!\,10^{36}} .
$$
[gram.json](gram.json) 含全部这些矩阵。程序核对 $w=1$ 时逐阶精确等于上游整数回执。取各阶核范数乘同阶一维 Hermite 多项式，求和后取 $p/2$ 次矩，给出 $\|\widetilde M\,\mathrm{diag}(\sqrt w)\|_{\rm HS}$ 的 p 次矩上端。理由是 Wick 配对中的每个图把顶点间的公共边一并收缩，绝对值不超过全部核范数之积。该上包的逐图配对数与一维 Hermite 矩相同。误差项用上游的矩阵取整误差范数乘 $\sqrt{\max w}$。

[angular.py](angular.py) 中的独立对照采用 $w_k=1+(p-2)(1+tk)^{-\alpha}$，用 HS 范数代替算子范数。这些权逐壳向上舍入，因加权的矩阵列平方非负而合法。仅取零列时由上式得到 $a_p\ge\|\|Ne_0\|\|_{L^p}$。若 $b_p$ 为同阶全局算子范数上端，$u=(1+9t)^{-\alpha}$，则
$$
 D^2\preceq u I+(1-u)e_0e_0^\top,\qquad
 \left\|\|ND\|_{\rm op}^2\right\|_{p/2}
 \le u b_p^2+(1-u)\min(a_p,b_p)^2.
$$
[joint.py](joint.py) 使用[正负谱分离](../stein/signed.json)与此式给出对照。

## 3　零列的标量积分

[单列脚本](single.py) 保留平方根正谱的分母效应。记 $m=M_{00}$，$r_\perp=\Pi_\perp M e_0$，$h=\sqrt{1+m}$。逐个特征值验证
$$
 \sqrt{1+x}=h+(x-m)/(2h)
             -(x-m)^2/[2h(\sqrt{1+x}+h)^2].
$$
在 $e_0$ 的谱测度下取期望，线性项为零。因 $\|N e_0\|^2=2+m-2 A_{00}$，得
$$
 \|N e_0\|^2\le (h-1)^2+\frac{\|r_\perp\|^2}{h(.539+h)^2},\qquad
 \|\Pi_\perp Ne_0\|\le\frac{\|r_\perp\|}{.539+h}.
$$
后式用 $(A-hI)e_0=(A+hI)^{-1}r_\perp$。$r_\perp$ 的矩按第 2 节限定列为零模、行非零，取整误差沿用全场上端。

由[原协方差系数](../stein/form.py)，在独立实标准高斯 $g_j$ 下
$$
 m=d+a g_0+c_0(g_0^2-1)+\sum_{j\ne0}c_j(g_j^2-1),\quad
 d=-e_1/q_0,\quad a=\ell(0,0,0)/\sqrt{q_0},\quad
 c_j=\operatorname{quad}(0,K_j,K_j)/q_j .
$$
共轭对转成两个独立实方向保留相同的平方系数。逐项检验 $c_j>0$ 及
$1+d-\sum_j c_j-a^2/(4c_0)>.9^2$。令 $\bar a=.08033148$，检查 $0\le a-\bar a<10^{-8}$。只保留前三项并把 a 换成 $\bar a$，仍有上述下端，故平方根的 $L^p$ 误差至多为
$$
 [10^{-8}\|g_0\|_p+\|\sum_{j\ne0} c_j(g_j^2-1)\|_p]/1.8.
$$
后一个范数由累积量 $2^{k-1}(k-1)!\sum_{j\ne0}c_j^k,\ k\ge2$ 及零均值递推。剩余单变量在 $[-10,10]$ 上按 .01 分格。每格用端点及顶点取二次式上、下端，标准高斯密度以 $.399 e^{-x^2/2}$ 在最靠零端点的值上包。对 $|x|>10$ 用 $|\sqrt{1+m}-1|\le\sqrt{|m|}$ 控制简化多项式，偶次尾矩用 Mills 上端和分部递推。正指数倒数和根式沿用[第一节](PROOF.md)的整数保护。

[single.json](single.json) 给出 $p=14$ 的零列上端 .155529，全矩阵图法直接限制到零列只能给 .223920。[column.py](column.py) 代回第 2 节的不等式。

## 4　二维矩阵与算子上端

[block.py](block.py) 同时取[独立算子估计](../stein_op/checked.json)和正负谱上端的较小值。对固定场记 $a=\|Ne_0\|,\ b=\|N\|_{\rm op},\ e=\|\Pi_\perp Ne_0\|$。$D N^2 D$ 的二次型在零模和非零模实长度上被以下非负矩阵控制
$$
 J=\begin{pmatrix}
 a^2 & \sqrt u\,e(a+b)\\
 \sqrt u\,e(a+b)&u b^2
 \end{pmatrix}.
$$
对角直接由算子范数给出。交叉用 $\|\Pi_\perp N^2e_0\|\le e(|N_{00}|+\|\Pi_\perp N\Pi_\perp\|)$。原算子的最大特征值非负且不超过 $\lambda_{\max}(J)$。为防 J 自身有负特征值，使用下述额外检查后才取迹幂。

逐点把 J 的两个非对角元改为 $\sqrt u\min\{ab,e(a+b)\}$，记改后为 $\widetilde J$。原交叉由 Cauchy 本来也不超过 $\sqrt u\,ab$，所以它仍是上包，且行列式非负。于是
$$
 E_\gamma\|ND\|_{\rm op}^{p}
 \le E_\gamma {\rm tr}\,\widetilde J^{p/2}
 \le {\rm tr}\, J(a_p,b_p,e_p)^{p/2}.
$$
最后一步先将迹展开为闭路的非负系数乘积，逐元以未截交叉的 J 上包。各单项式总次数 p，用 Hölder 将每个变量换成其 p 范上端。$a_p$ 可再取 $\min(a_p,b_p)$，$e_p$ 用第 3 节 $\|r_\perp\|_p/1.439$。右侧是标量上端组装的矩阵的迹幂，未假设它逐点控制原场。把这一上端取 $2/p$ 次幂，与第 2 节、全局谱上端取小，再加全矩阵 HS 费用即得 L。浮点格搜仅建议耗散参数，选取后的不等式在 [angular.py](angular.py) 用有理数、整数根式和逐项保护重算。

## 5　复算和误差

仓库根目录按下列顺序运行，每项标准输出应与同名 JSON 对照。后续脚本读取所保存的前序回执。

~~~text
python -B -X utf8 goal03_dynamic/stein_diss/gram.py
python -B -X utf8 goal03_dynamic/stein_diss/angular.py
python -B -X utf8 goal03_dynamic/stein_diss/joint.py
python -B -X utf8 goal03_dynamic/stein_diss/single.py
python -B -X utf8 goal03_dynamic/stein_diss/column.py
python -B -X utf8 goal03_dynamic/stein_diss/block.py
~~~

最终结果只需要第 3 节的投影计算与第 4 节的谱上端，前面保留不同强度的对照。各矩是同一稳态耦合的解析比较量。高斯尾积分和取整误差已支付，没有新抽样或时间演化。不能从这些矩直接推出原准备律、离散步长、相机方向 KL 或三维临界指数。
