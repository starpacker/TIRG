# 反向漂移的带权流速矩与六零腿相关

原三维连续稳态上可以给出含六条零动量腿的反向漂移相关的有限上端。以默认的静态矩输入，逐腿绝对值和 Hölder 仍丢失过多信息。这一上端不足以判定该有符号相关的物理大小。

## 1　真实流守恒恒等式

沿用[有限盒](../lag_cv/PROOF.md)的实正交坐标。场有 123 个实方向，复 Fourier 表示中共轭腿都计入平方和。令

$$
 z=X_0,\quad Y=z-.824,\quad \phi=X-ze_0,\quad
 U=Y^2+.115\|\phi\|^2,\quad K_i=9|i|^2,\quad q_i=K_i+2.974.
$$

用 $B$ 表示物理漂移，$L=\Delta+B\cdot\nabla$，$S=\nabla\log\mu$，$v=B-S$。以 $D_v=\partial v$ 表示行指标为输出的导数，$C=D_v-D_v^\top=\partial B-\partial B^\top$，$E=(D_v+D_v^\top)/2$。下式用的是物理稳态积分，$\chi=U^j$，$0\le j\le3$。

$$
 \boxed{\ \mu\chi(\|E\|_F^2-v\cdot\partial B v)
 =\tfrac14\mu\chi\|C\|_F^2+\mu\,v\cdot C\nabla\chi
    +\tfrac12\mu\,\|v\|^2 L\chi .\ }
$$

证明从 [159](../../research159/proof.md) 的
$\mu(C-D_v):\partial w=-\mu\,w\cdot(\partial B-D_v)v$
出发。取 $w=\chi v$。第一项用
$(C-D_v):D_v=\|C\|_F^2/4-\|E\|_F^2$。
另两项分别按 $\mu$ 分部和 $\operatorname{div}(\mu v)=0$ 处理，

$$
 -\mu\,v\cdot D_v\nabla\chi
  =\tfrac12\mu\|v\|^2(\Delta+S\cdot\nabla)\chi,\qquad
 -\mu\,\chi v\cdot D_v v
  =\tfrac12\mu\|v\|^2 v\cdot\nabla\chi .
$$

先令 $\chi$ 乘紧支撑光滑截断平方，在半径 R 内为一，2R 外为零，一、二阶导数分别为 $O(R^{-1}),O(R^{-2})$。上式对该紧支撑权直接成立。右侧和漂移项所需的速度及得分按 159 只有多项式增长，均有可积控制。对非负的导数平方项先用 Fatou 得可积，再取极限恢复等号。

令 $W_j=\mu U^j\|v\|^2$，$C_j=\mu U^j\|C\|_F^2$。由实反对称矩阵的奇异值成对、$\|\nabla U\|^2\le4U$ 及 $LU\le30.41$，右侧上端为

$$
 \Xi_j=C_j/4+j\sqrt{2W_{j-1}C_j}
      +\tfrac j2[30.41+4(j-1)]W_{j-1},
$$

$j=0$ 时只保留第一项。令 $A=\langle X,KX\rangle$。对 $k=390,395,\ldots,475$，
$c=1-.03058\sqrt k-.0004k$，取 $c>0$。按[非零模耗散](../edge2/PROOF.md)的配方，在 $A\le k$ 上有
$-v\cdot\partial Bv\ge\sum_{i\ne0}(1+cK_i)|v_i|^2$。
在 $A>k$ 上右侧另减 $.008A\|v\|^2/(1-c)$。写 $u_*=1476/.453$，则

$$
 \mu[A U^j\|v\|^2\,1_{A>k}]
 \le b_{j,k}
 =202^j50000^2\left[k e^{95.324-.3k}
  +.81\frac{1476\sqrt{10000u_*}}{4530-1476}
     e^{.012(u_*-10000)}\right].
$$

确切地，令 $R=\int X^4$，$\lambda=\max(1,R^{1/4}/10)$。由 $U\le2\|X\|^2+2(.824)^2\le202\lambda^2$，$\|v\|\le50000\lambda^3$，在 $R\le10000$ 用 [154](../../research154/proof.md) 的指数矩，在更高区用 $A\le8100\lambda^2$ 和 [157](../../research157/proof.md) 的尾界。额外幂次不妨碍单调性，因为 $R^{(8+2j)/4}/[e^{.012 R}\sqrt R(.453R-1476)]$ 在 $R\ge10000$ 递减。程序用指数函数倒数和 300 阶正项和。壳 $K_i=9,18,45$ 的尺寸 $n_i=6,12,24$，每个壳是单一立方群轨道。故

$$
 \mu U^j|v_i|^2\le\frac{\Xi_j+.008 b_{j,k}/(1-c)}{n_i(1+cK_i)}.
$$

## 2　独立的矩分割与 Hodge 投影

以 $U_f$ 表示[高斯散度自由流](../hodge/flow.py)，与标量权 $U$ 区分。[shell.py](shell.py) 逐壳在原四次多项式的输出位置取权 $1_{K=K_i}$，沿用 [hodge](../hodge/) 的精确 Wick 展开、同一生成元消去和高阶平移界。所得 $\mu\|\Pi_{K_i}U_f\|^2$ 上端分别小于 .325307、.309840、.120111。由 [force_cv](../force_cv/PROOF.md) 的正交关系，$\|v-U_f\|_{L^2(\mu)}\le.24386$。用三角和壳平均给单模

$$
 V_{2,i}=\frac{(\sqrt{\mu\|\Pi_{K_i}U_f\|^2}+.24386)^2}{n_i},\qquad
 V_{4,i}=\frac{2010}{2n_i(1+.165K_i)}
$$

分别控制二、四矩。后一式来自 [sensor.json](../hodge/sensor.json) 的非零模四矩及 $\|v\|^2\ge2|v_i|^2$。全场二、四矩分别取 [1.188407](../current_cv/shift.json) 和 [4205](../hodge/sensor.json)。

给定 $M_m\ge\mu U^m$，若 $\mu H^2\le B_2,\mu H^4\le B_4$，可直接用 $\mu H^2 U^j\le\sqrt{B_4 M_{2j}}$。对 $m>2j>0$，令 $r=m/j$，对每个 $a>0$ 另有

$$
 \mu H^2 U^j
 \le a^j B_2+\sqrt{B_4 M_m(2/r)^2(1-2/r)^{r-2}a^{2j-m}}.
$$

这是在 $U>a$ 上极大化 $(U^j-a^j)^2/U^m$ 后作 Cauchy。[weighted.py](weighted.py) 对 $H=\|v\|,|v_i|$ 分别应用。再按全场除以壳大小、单模直接分割和第一节的壳上端取最小。浮点数只提议分割点和根的候选，所用分数次幂都用整数幂比较验证上侧。

|$K_i$|$\mu\lvert v_i\rvert^2$|$\mu U\lvert v_i\rvert^2$|$\mu U^2\lvert v_i\rvert^2$|$\mu U^3\lvert v_i\rvert^2$|
|---|---:|---:|---:|---:|
|9|.110492|2.422|53.081|1435.141|
|18|.053400|1.241|23.715|579.874|
|45|.014526|.426|5.438|133.436|

## 3　静态权的输入

沿用 [channel/orbit.py](../channel/orbit.py) 的同一耦合及其上游预算。$Z\sim N(.824e_0,Q^{-1})$，$W=X-Z$，$s=\|W\|$，$u=|W_0|$，$w=\|W_\perp\|$，$T=\langle W,KW\rangle$，$\xi=|Z_0-.824|$，$V=\|Z_\perp\|$。旋度的 Frobenius 范数平方为 $\sum_i d_i|X_i|^2$，其中
$d_i=\sum_{p:p+i\ {\rm retained}}(K_p-K_{p+i})^2/625$。
枚举得 $d_0=0$，$\max_{i\ne0}d_i/K_i=6.8832$。
[static_mom.py](static_mom.py) 展开

$$
 [(\xi+u)^2+.115(V+w)^2]^j
 [\|C(Z)\|_F+\sqrt{6.8832T}]^k,\qquad k=0,2 .
$$

位移单项式 $u^a w^b T^{h/2}$ 的总次数 $m=a+b+h$。令 $r\ge\max(m,2)$，$x=m/r$，$H=\min(b+h,2x)$，$e=\min(H,h)$。先用 $9w^2\le T\le81w^2$，再对 $u^2+w^2=s^2$ 取角向极大值，则该单项式的 $L^{1/x}$ 范数上端为

$$
 81^{(h-e)/2} 9^{-(H-e)/2}
 \left(\frac{a}{m-H}\right)^{a/2}
 \left(\frac{m-a-H}{m-H}\right)^{(m-a-H)/2}
 (\mathbb E s^{r-2}T)^{H/2}(\mathbb E s^r)^{x-H/2}.
$$

零次因子均取一。最后一步为 Hölder。高斯余项分配 $1-x$，$\xi$ 独立于 $V,C(Z)$，后两者再作 Hölder。高斯平方长度的第 p 累积量为 $2^{p-1}(p-1)!\sum\lambda_i^p$，$\lambda_i$ 为相应方差权。非整数阶用相邻偶次矩插值。这里没有假设 $Z,W$ 独立。

## 4　任意四腿时刻的上界

对 $0\le y\le t_j\le x\le.016$，四条非零腿的壳为 $9,45,18,18$。令 $H_i=v_i$ 或 $B_i+q_iX_i$。由 $|Y_x|^6\le U_x^3$ 及指数 $(2,6,6,6)$ 的 Hölder，对 $\ell=2,3$ 得

$$
 \left|\mathbb E Y_x^6 H_i(X_y)\prod_{j\ne i}X_j(t_j)\right|
 \le (\mu |H_i|^2 Q_\ell)^{1/2}
      \prod_{j\ne i}(\mu |X_j|^6 Q_{6-\ell})^{1/6}.
$$

右侧各项先把末点权分别条件化，再用[真实半群上端](../lag_cv/PROOF.md)
$Q_l=\sum_{a=0}^l\binom la(.016)^{l-a} U^a\prod_{r=a}^{l-1}(30.41+4r)$，
适用于所有所需滞后，允许时刻重合。反向漂移偏差 $D_i^-=B_i+q_i X_i-2v_i$ 按三角合并。

[history.py](history.py) 中 $|X_i|^6$ 按 $|Z_i|+|W_i|$ 展开。对 $u^a w^b|W_i|^m$ 置 $n=a+b+m,\ x=n/r,\ H=\min(b+m,2x),\ e=\min(m,H)$。替换上一节的前因子为
$2^{-m/2}(2/n_i)^{\min(x,m/2)} K_i^{-e/2}9^{-(H-e)/2}$，并将角向因子中的总次数替换为 n。理由是先在 $L^{1/x}$ 范数内对壳共轭对作群平均，$m/x\ge2$ 时用幂和，反之用 Jensen。壳欧氏长度同时不超过 $w,\sqrt{T/K_i}$。高斯 $|Z_i|^2$ 是均值 $1/q_i$ 的指数变量，与 $V$ 用 Hölder。漂移项用

$$
 |B_i+q_i X_i|\le (1.974+z^2/2)|X_i|
 +(|z|/2+1.62)\|\phi\|^2+\sqrt{122}\|\phi\|^3/6 .
$$

这里 $|z|\le.824+|Y|$，空间卷积用 Cauchy 和带限 $L^\infty$。平方后含 $|X_i|$ 或 $|X_i|^2$ 的项在立方群平均下分别以 $\|\phi\|/\sqrt{n_i}$ 和 $\|\phi\|^2/n_i$ 支付。

|$K_i$|仅 $v_i$ 的相关上端，$\ell=3$|完整 $D_i^-$ 的相关上端，$\ell=3$|
|---|---:|---:|
|9|24.129|125.274|
|18|20.184|135.809|
|45|13.252|151.762|

这些值均为保守上端。它们无法辨明符号，也不给出任何误差必然超过预算的下界。主要损失来自高次位移矩、非线性漂移的整场估价和不同时刻的逐腿分离。

## 5　复算与证据范围

在仓库根目录分别运行

~~~text
python -B -X utf8 goal03_dynamic/six_defect/static_mom.py
python -B -X utf8 goal03_dynamic/six_defect/shell.py
python -B -X utf8 goal03_dynamic/six_defect/weighted.py
python -B -X utf8 goal03_dynamic/six_defect/history.py
~~~

各自标准输出依次与 static.json、shell.json、weighted.json、history.json 对照。后两项读取保存的前两项回执，及所引上游回执。改进的上界可由 `goal03_dynamic.six_defect.weighted.estimate(U)` 传入，U 取整数阶至有理上端的字典或从零阶起依次排列的数组。结果中 `mode[K][j]['upper']` 是单个带符号 Fourier 模的上端。输入须在同一物理测度上成立。

本页未增加抽样。静态成本继承所引共同耦合和高斯辅助表的数值与抽样假设。有限展开没有丢弃高阶尾项。连续稳态运算不支付原准备律与离散时间步的转移误差，这两项仍待控制。这里没有更改相机、物理生成元或验收条件。

## 6　真实尾部矩输入与反向多项式

[lyap_price.py](lyap_price.py) 将真实生成元的[六至十二阶上端](../tail/lyapunov.json)输入第二节，其余量保持原有上界。由 [lyap_price.json](lyap_price.json)，全场 $W_3$ 由 11335.307 降至 6432.809。按壳 9、18、45，$\mu U^3 |v_i|^2$ 降至 747.181、398.104、112.346。第四节 $\ell=3$ 时的速度相关上端相应降至 17.656、16.874、12.202。

进一步令 $T_f=v-U_f$，$R_i=B_i+q_iX_i-2U_{f,i}$，则 $D_i^-=R_i-2T_{f,i}$。这让漂移中显式的二次流先与正向漂移合并。写 $G=Z-.824e_0$，$P=G+W$，$\sigma=\sum_j1/q_j$。固定非零 i，有

$$
\begin{aligned}
 u(j,k)&=\frac{(K_j-K_i)q_j+(K_k-K_i)q_k}{50(q_i+q_j+q_k)},\quad j+k=i,\\
 U_{f,i}&=\sum_{j+k=i}u(j,k)P_jP_k,\\
 R_i&=(1.974-.824^2/2)P_i
 +\sum_{j+k=i}[-.412+(K_j+K_k-K_i)/100-2u(j,k)]P_jP_k
 -\tfrac16\sum_{a+b+c=i}P_aP_bP_c .
\end{aligned}
$$

[reverse.py](reverse.py) 逐项按 W 次数 d 和 G 的 Wick 阶 l 分开。二次项不能缩并，三次项收缩后的线性系数另减 $\sigma/2$，作用于 $P_i$。对固定 $(d,l)$ 和目标 $L^p$ 范数，令 $dp\le r\le14$，$b=2d/r$，$e=2/p-b$，有高斯腿时要求 $e>0$。对有序位移指标 I 定义
$w(I)=(\epsilon+\sum_{i\in I}K_i/d)^b$。利用凹性

$$
 \sum_I w(I)|W_I|^2\le s^{2d-2b}(T+\epsilon s^2)^b.
$$

将该式开根取 $L^{r/d}$ 范数，至多为
$(\mathbb E s^{r-2}(T+\epsilon s^2))^{d/r}$，$\epsilon=.1,1$。令 F 为此次数下的有序对称核，已含二项式系数。对位移槽 Cauchy，余下高斯系数按 $L^{2/e}$ 估价，上端为

$$
 \left(\sum_{I,J}\frac{|F(I,J)|^2}{w(I)\prod_{a\in J}q_a}\right)^{1/2}
 \|{\rm He}_l(N)\|_{2/e},\qquad N\sim N(0,1).
$$

$d=0$ 时删去位移权并令 $e=2/p$。$l=0$ 时直接用常数范数。上式的证明是对固定 I 的高斯 Wick 和、任意偶阶，按无自配对的图逐项估价。每个图中沿相邻顶点之间的全部公共边一次收缩，Frobenius 范数不超过两者之积。共轭产生的符号置换保持范数。图数等于一维 Hermite 多项式相应偶矩。对 I 的平方和用 Minkowski，非偶阶在相邻偶矩之间插值，包括 $L^2$ 以下用二范上界。高斯与 W 之间只用 Hölder。

两项确定性卷积单独处理。$d=2,l=0$ 时用乘积权 $[(\epsilon+K_j)(\epsilon+K_k)]^{b/2}$，上述位移界仍由凹性成立。对 $A_j=(\epsilon+K_j)^{b/4}W_j$，用 $\sum_{j+k=i}|A_j A_k|\le\sum_j |A_j|^2$，故核只取加权最大值。$d=3,l=0$ 时用

$$
 |(W^3)_i|\le s^2\sum_j |W_j|
 \le s^2\sqrt{T+\epsilon s^2}\sqrt{\sum_j1/(\epsilon+K_j)}.
$$

取 p 次方，用 $T+\epsilon s^2\le(81+\epsilon)s^2$ 支付超出一次的幂，余下矩为 $\mathbb E s^{3p-2}(T+\epsilon s^2)$。各阶相加后对多项式 $H=U_{f,i},R_i$ 用
$\|\sqrt{U^j}H\|_2\le M_m^{j/(2m)}\|H\|_{2m/(m-j)}$，
$2j\le m\le12$，$j=0$ 用二范。对 $T_{f,i}$ 则用第二节的分割，二矩上端 $.24386^2/n_i$，四矩范数上端 $V_{4,i}^{1/4}+\|U_{f,i}\|_4$。最后用第四节的真实半群传递。

|$K_i$|$\mu U^3\lvert T_{f,i}\rvert^2$ 上端|完整反向相关上端，$\ell=3$|
|---|---:|---:|
|9|352.071|90.289|
|18|186.069|100.246|
|45|80.428|102.143|

在仓库根目录运行以下两步。回执依次为 [lyap_price.json](lyap_price.json) 与 [reverse.json](reverse.json)。

~~~text
python -B -X utf8 goal03_dynamic/six_defect/lyap_price.py
python -B -X utf8 goal03_dynamic/six_defect/reverse.py
~~~

末两步没有新增随机事件，静态和滞后前提同上。分开 $R_i,T_{f,i}$ 对完整反向相关有改进，但没有单独改进速度矩。剩余差距依然大，此处的上端不能作为有符号传播收敛的证据。
