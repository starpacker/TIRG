# 同一 Stein 耦合中的非零 Fourier 模位移

取[新的联合生成元](../stein/PROOF.md)，$X$ 为连续主动稳态，$Z=b e_0+G$ 为比较高斯，$b=.824$，精度 $q_i=K_i+2.974$，$K_i=9|i|^2$。令
$$
 W=X-Z,\quad s=\|W\|,\quad T=\langle W,KW\rangle,\quad V=\|W_\perp\|.
$$
这里的 $W_i$ 为**一个带方向的复 Fourier 模**，一对共轭模的实长度是 $\sqrt2|W_i|$。从一份共同耦合得到下列 $\|W_i\|_p$ 上包。保留了单模测试没有优于径向测试的分项。

| $K_i$ | 4 | 6 | 8 | 10 | 12 | 14 |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | .077564 | .152604 | .233804 | .320807 | .412222 | .506887 |
| 18 | .054846 | .116828 | .187201 | .267503 | .353317 | .445133 |
| 45 | .027782 | .064953 | .122163 | .189534 | .266381 | .350249 |

以相同的噪声价格和 [原混合矩法](../stein_diss/PROOF.md) 作比较，$K_i=45$ 的六阶上端由 .110099 降至 .064953。表列每项均优于原混合矩法。下文第一节的改进径向界在壳 9 的六个阶次和壳 18 的四阶最优，其他项由单模测试取紧。

## 一　保留非零模长度的径向界

令 $P_p=E s^{p-2}T$。沿用 [Stein 耗散](../stein_diss/PROOF.md) 的参数 $H,\beta,c,h,C,r_0$，其中 $r_0=.00141911$ 是零模常力上端。外层噪声的 HS 价格来自 [分谱](../stein/signed.json)，算子价格在分谱和 [Schur 价格](../stein_op/checked.json) 之间取小。二阶算子价格也可继承四阶价格。在同一联合生成元下 $p=2,4,\ldots,28$ 均为多项式测试。令 $\eta=1-h^2/c$，对用到的参数 $c>0,\eta>0$。点态有
$$
 (1-\eta)s^2+cT-2h|W_0|\sqrt T
 =\frac{cTV^2}{s^2}
  +\left(\frac{\sqrt c\,|W_0|\sqrt T}{s}-\frac{hs}{\sqrt c}\right)^2 .
$$
$s=0$ 取连续延拓。故可直接支付
$$
 Q_p=E s^{p-4} TV^2\le \frac1c\max_{x\ge0}
 x^{p-2}(C+r_0x-\eta x^2).
$$
这里 $x=\|s\|_p$，最大值用原证明的根式核验。对 $p\ge4$，壳 $k$ 的实维数为 $n_k=6,12,24$，各为单立方群轨道。把各共轭对实长度记为 $r_j$。有 $T\ge k\sum_j r_j^2$，$V^2\ge\sum_j r_j^2$，$s\ge V$，于是
$$
 E|W_i|^p\le \frac{Q_p}{k n_k 2^{p/2-1}} .
$$
原上端用 $P_p$ 代替 $Q_p$。这种新价格也能用于后面含有多条非零位移腿的混合项。用到的两个价均属本次同一耦合。

## 二　单对投影的耗散

取 $i$ 分别为 $(1,0,0),(-1,-1,0),(1,2,0)$，$k=K_i$。令
$$
 U=P_{\pm i}W,\quad r=\|U\|,\quad D=W-U,\quad H_*=Z+D,\quad
 x=|W_0|,\quad Y=D-W_0 e_0,\quad y=\|Y\|,\quad t=\sqrt{\langle Y,KY\rangle}.
$$
有 $r^2+y^2=V^2$，$x^2+V^2=s^2$，$T=kr^2+t^2$。将 $B(X)-B(Z)$ 依次分为 $B(H_*+U)-B(H_*)$ 与 $B(Z+D)-B(Z)$。

首项在 U 上的三次力贡献恰为
$$
 -\frac12\int U^2(H_*+U/2)^2-\frac1{24}\int U^4 .
$$
自驱动的纯 U 部分因动量为零或 $\pm2i$ 与 U 正交，交叉部分为 $.02\int U^2 K H_*$。若 $2i$ 在球外，后者为零。否则令 $J=H_*+U/2$。由于 $U^2=r^2[1+\cos(2i\cdot x+\varphi)]$，乘 $U^2$ 的压缩矩阵中 $\{0,\pm2i\}$ 构成一个独立子块，$4i$ 总在球外。这个子块对 $\int U^2J^2/r^2$ 的贡献为
$$
 J_0^2+2|J_{2i}|^2+2J_0\operatorname{Re}(e^{-{\rm i}\varphi}J_{2i})
 \ \ge\ |J_{2i}|^2.
$$
其余子块非负。交叉驱动至多为 $.08 k r^2 |J_{2i}|$。配方得到首项沿 U 的内积不超过 $-\lambda_i r^2$，其中
$$
 \lambda_i=1+k-.0032 k^2\,1_{2i\in S}.
$$

非零模不承受常力 R。记 $\zeta=\|r\|_p$，$f_i=(B(Z+D)-B(Z))_i$，$m_i=\|(\sum_j|M_{ij}|^2)^{1/2}\|_p$。单位噪声差为 $N=\sqrt{I+M}-I=M(2I+N)^{-1}$，故单行长度至多为 M 相应行的 $1/1.539$ 倍。真实共轭对的噪声迹是单行长度平方的两倍，径向二阶变分的方向项也被该迹控制。对 $r^p/p$ 用联合生成元与 Hölder 得
$$
 \lambda_i\zeta^p\le
 \sqrt2 E r^{p-1}|f_i| + 2(p-1)(m_i/1.539)^2\zeta^{p-2}.
 \tag{1}
$$

## 三　投影余力的分项上界

下节表中的 A 为只依赖高斯的系数，所需估计均写为 $A x^\alpha y^\beta t^\chi$。设 $J=S\setminus\{0,\pm i\}$。定义
$$
 L_{iv}=\left[.02(K_{i-v}+K_v-k)-b\right]G_{i-v}
  -\tfrac12(G^2)_{i-v},\qquad v\in J\cup\{0\}.
$$
$G$ 在球外置零，$G^2$ 的卷积保留全部输出。$v\ne i$，因此该二次核的常数收缩为零。展开恰为
$$
\begin{aligned}
 f_i={}&L_{i0}W_0+\sum_{v\in J}L_{iv}Y_v
 -\tfrac12G_i W_0^2-W_0(GY)_i-\tfrac12(GY^2)_i\\
 &+\sum_{v+u=i}[-b/2+.01(K_v+K_u-k)]Y_vY_u
 -\tfrac12W_0(Y^2)_i-\tfrac16(Y^3)_i .
\end{aligned}
$$
回执按上述八项命名为 zero、D、a、g、op、b、c、e。每项分别选取下述任一有效上端。

* zero 和 a 直接使用 $|L_{i0}|x$ 与 $|G_i|x^2/2$。圆高斯 $E|G_i|^{2d}=d!/q_i^d$。
* D 和 g 用 $w=0,1$。对 v 行取平方和开根，行分别为 $L_{iv}/K_v^{w/2}$ 或 $G_{i-v}/K_v^{w/2}$。位移因子是 $y^{1-w}t^w$，g 另乘 x。后一个行的长度平方是独立实高斯平方和，先将共轭两腿权重平均。若每个实自由度的方差权为 $\sigma_j$，d 阶累积量为 $2^{d-1}(d-1)!\sum\sigma_j^d$，据此递推矩。
* op 用 $w=0,1,2$。令 $A_{vu}=G_{i-v-u}/(K_vK_u)^{w/4}$。将其与共轭转置放入厄米扩张的非对角块。它对实高斯线性，两个方差块对角值都是 $\sum_u E|A_{vu}|^2$，因为相异行的同一列所取动量不同。用[迹矩引理](../stein_square_review/REVIEW.md)上包算子范数。配以 $y^{2-w}t^w/2$，理由为 $\sum K_v^{w/2}|Y_v|^2\le y^{2-w}t^w$。
* b 与 c 也用 $w=0,1,2$，在 $u+v=i$ 上取原系数绝对值除以 $(K_vK_u)^{w/4}$ 的最大值。对 $Y_vY_u$ 作 Cauchy，配 $y^{2-w}t^w$。c 另乘 x 并包含 $1/2$。
* e 用 $w=1,2$。先对 $(Y^2)_a$ 用加权 Cauchy 并求平方和，得
$$
 \|Y^2\|\le y^{2-w}t^w\max_a
   \left(\sum_{u+v=a,\ u,v\in J}(K_u K_v)^{-w/2}\right)^{1/2}.
$$
  最后再乘 $y/6$。

M 的固定行和 L 的两种行由 [terms.py](terms.py) 作 Wick 计算。与[独立热算子核验](../stein_noise_review/REVIEW.md)相同，先按 $10^{-9}$ 向零取整白化的有序核。逐个输出在普通单项式中与共轭相乘，合并后以 $1+\Delta/2+\Delta^2/8$ 恢复正常序系数，其中 $\Delta=\sum_j\partial_j\partial_{-j}$。对平方范数使用图估计和一维 Hermite 普通幂，取整余项逐有序槽计费。常数和线性槽各至多 123，二次槽按实际输入数计算。所有平方根和高次根都以整数幂验证。

## 四　混合矩的有理复算

对每项 $A x^\alpha y^\beta t^\chi$ 选 $1\le h\le p$ 和偶数 $R\le28$，置
$$
 E_*=(h-1+\alpha+\beta+\chi)/R,\qquad 1/j\le h/p-E_* .
$$
若 A 为常数可取 $j=\infty$。令 $u,v,w\ge0$ 的和为 $E_*$。取 $d=2,4$，用 $B_R=P_R,Q_R$ 各对应一项。按共同立方群对称及 $9y^2\le t^2$ 分别有
$$
\begin{aligned}
 E s^{R-d}V^{d-2}r^2&\le 2 B_R/(n_k k),\\
 E s^{R-d}V^{d-2}t^2&\le B_R,\qquad
 E s^{R-d}V^{d-2}y^2\le B_R/9 .
\end{aligned}
$$
分别取 u、v、w 次幂，另取 $r^{p-h}$ 支付 $\zeta^{p-h}$。余下的 $t^{\chi-2v}$ 用 $(9y)^{\chi-2v}$ 代替。定义
$$
 D(a,b)=\max_{\xi^2+\eta^2=1}|\xi|^a|\eta|^b
       =\big(a/(a+b)\big)^{a/2}\big(b/(a+b)\big)^{b/2}
$$
，零次幂按连续极限取 1。依次在 $(r,y)/V$ 及 $(x,V)/s$ 中取最大值。只用所有指数非负的选择，由 Hölder 得
$$
 \begin{aligned}
 E r^{p-1}|A|x^\alpha y^\beta t^\chi
 \le{}&\zeta^{p-h}\|A\|_j B_R^{E_*}
    (2/(n_k k))^u 9^{\chi-2v-w}\\
 &{}\cdot D(h-1-2u,\beta+\chi-2v-2w)
  D(\alpha,h-1+\beta+\chi-dE_*).
 \end{aligned}
$$
以上未假定 W 与 Z 独立。把 (1) 除以 $\zeta^p$，各个上端成为 $\zeta^{-h}$ 的正系数倍。若 $\zeta=0$ 无需证明。只要在一个正有理候选点，全部选中上端之和不超过 $\lambda_i$，则更大的 $\zeta$ 不可能满足 (1)。候选参数的浮点选择不决定判决。程序重新用有理幂外包验证，并再对各分项向上取整后求和。

[结果](checked.json) 的 TV2 为 $Q_R$ 上端。leg 中 prior 用 $P_p$，radial 用 $Q_p$，direct 为式 (1) 的单模估计。pair_test 是 $\zeta$ 的检验点，choice 的字段依次为 $\alpha,\beta,\chi$，随机因子名，R，j，u，v，w，d。常数系数的 j 用 0 表示。part 为在检验点求得的除后分项。

从仓库根运行以下两步，分别与 [terms.json](terms.json) 和 [checked.json](checked.json) 核对。第二步读已保存的第一步回执。

~~~text
python -B -X utf8 goal03_dynamic/stein_leg/terms.py
python -B -X utf8 goal03_dynamic/stein_leg/check.py
~~~

本节未新增样本，没有改动原物理过程。它只提供新耦合中的静态位移矩，不能与旧位移预算在同一混合项内互换。准备律、离散时间步和真实带符号传播误差仍需另行核对。
