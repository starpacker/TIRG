# 同刻带六个零模的标记漂移

在真实三维连续主动稳态，反向生成元中标记一条模并令其他三条也在该时刻，可以用稳态分部精确消去得分。纯高斯收缩给一个负的小项，真实稳态修正的上端明显更大，目前不能判定总符号。

设 $Y=X_0-.824$，四个槽依次为 $a,d,d,c$，动量 $a=(1,0,0)$、$d=(-1,-1,0)$、$c=(1,2,0)$。标记槽 i，令 $F_i=Y^6\prod_{j\ne i}X_j$。重复的 d 中只标记一次，尚未计外层的两次出现。$K_i=9|i|^2,\ q_i=2.974+K_i$。沿用[单模漂移证明](../force_mode/PROOF.md)里的 $U_f$，定义
$$
 D_i=B_i+q_iX_i,\qquad R_i=D_i-2U_{f,i},\qquad
 D_i^-=B_i+q_iX_i-2v_i.
$$
以下均是 $|\mu F_i H_i|$ 的上端。空间反射使目标期望为实数。

| 标记 | $R$ 的分离上端 | 直接估计 R | 直接估计 $U_f$ | 直接估计 D | 反向 $D^-$ |
|---|---:|---:|---:|---:|---:|
| a | .791437 | .417696 | .041218 | .401084 | .750988 |
| d | .685391 | .380123 | .033503 | .373555 | .986456 |
| c | 1.403677 | .770624 | .049908 | .812385 | 2.214280 |

[带符号上下端及组别](checked.json)和[正反向回执](forward.json)均保留完整精度。分离上端取 $j=2,3$ 下
$(\mu U^j|R_i|^2)^{1/2}(\mu |Y|^{12-2j}J_i^2)^{1/2}$
的较小值，其中 $U=Y^2+.115\|X_\perp\|^2$，取自[单模回执](../force_mode/checked.json)与[新耦合的三腿回执](../orbit_new/prices.json)。$J_i$ 是[标记三腿](../six_j/PROOF.md)按方向平均后的均方根。估 D 的分离对照另按 $D=R+2U_f$ 用三角。

## 1　精确的高斯项和得分项

比较律 $\gamma$ 下可见非零模没有相反动量。常数和线性部分无贡献。二次流的两条腿不能与三条旁腿配完，六个零模也不能吸收剩下的非零动量。三次项必须将有序三腿分别匹配全部旁腿。三阶卷积的系数 $-1/6$ 被 $3!$ 个匹配抵消，重复的 d 也满足这一计数。故

$$
 \gamma F_iD_i=\gamma F_iR_i=
 -\frac{15}{2.974^3\prod_{j\ne i}q_j},\qquad
 \gamma F_i U_{f,i}=0.
$$

在真实 $\mu$ 上，令 $S=\nabla\log\mu$，则由 [159](../../research159/proof.md) 的增长界可分部，$\mu F_i S_i=-\mu\partial_{-i}F_i=0$。导数指标来自实 Fourier 坐标转入复基。即使标记 d，另一条 d 仍与之同向。因此有精确恒等式

$$
 \mu F_iD_i^-=2q_iM_*-\mu F_iD_i,\qquad
 M_*=\mu Y^6X_aX_cX_d^2.
$$

上表使用[静态上端](../six_static2/checked.json)与[另一静态回执](../orbit_new/prices.json)中较小的 $|M_*|$。这里取小只涉及同一物理期望。若读出时刻不同，$\partial_{-i}$ 还会作用于真实半群，不能直接复用这个消去。

## 2　三腿和标记槽共同展开

沿用[单模漂移证明](../force_mode/PROOF.md)的符号和[同一新耦合](../stein_diss/block.json)。记 $G=Z-.824e_0,\ W=X-Z,\ \xi=|G_0|,\ u=|W_0|,\ w=\|W_\perp\|,\ s=\|W\|,\ T=\langle W,KW\rangle$。其中 $P_r,Q_r$ 分别控制 $E s^r$ 和 $E s^{r-2}T$。标记壳的维数为 $N_i$。对每一组标记力 f，含 a 条零模位移、b 条非零位移，壳均方根至多为
$$
 u^a w^{b-\theta} T^{\theta/2}\sqrt{Z_f(\theta)} .
$$
$0\le\theta\le1$，若 $b=0$ 则取零。$Z_f$ 是[前述同组 Wick 收缩](../force_mode/group.py)中的高斯函数。正向 D 与 R 只在二次有序核不同，前者的系数为 $-.412+(K_p+K_l-K_i)/100$。

三条旁腿按壳抽取位移数 $q=(q_1,q_2,q_3)$。本节 q 在下标 1、2、3 时表示计数。剩余高斯系数按[原轨道估计](../six_static/PROOF.md)记为 $C_{q+e_i}$，$e_i$ 是标记壳的计数单位向量。$S_j$ 是对应壳的位移实欧氏长。将标记槽整体当作一条测试腿，故[标记三腿公式](../six_j/PROOF.md)给出的系数为
$\sqrt{N_i}\, C_{q+e_i}\prod S_j^{q_j}$。
标记 d 又取出另一条 d 位移时，用 $\sum_e|T_e W_e|\le\|T\|S_d/2$。不要求测试腿与高斯独立。

从 $Y^6$ 抽出 l 个零模位移。先保留全无位移的有符号值，仅对其余各项估价。除已知组合数和 $\sqrt{N_i}$ 外，每项绝对值上端为以下积分

$$
 E\left[\xi^{6-l} C_{q+e_i}\sqrt{Z_f(\theta)}
 u^{l+a} w^{b-\theta} T^{\theta/2}\prod S_j^{q_j}\right].
$$

写 $A=l+a,\ n=\sum q_j,\ B=b+n,\ m=A+B$，选 $r\in\{2,4,\ldots,14\}$、$r\ge m$，令 $x=m/r,\ d=1-x$。高斯块用 $1/d$ 范，位移块用 $1/x$ 范。$d=0$ 仅用于高斯上包为常数的项。若 $d>0$，令 $g=(6-l)/d$，以 $\xi^g d\gamma$ 为权，对高斯块用 Hölder，任取 $0<v<d$ 可得
$$
 (E_\gamma \xi^g Z_f^{1/(2v)})^v
 (E_\gamma \xi^g)^{d-v}
 \|C_{q+e_i}\|_{1/(d-v)} .
$$
这里 $C$ 独立于 $G_0$。若 $Z_f$ 只依赖 $\xi$，则首因子中直接取 $v=d$，后两者换为 $\|C\|_{1/d}$。若 C 恒为 $1/48$，亦可取 $v=d$，后两者换为该常数。分数幂在相邻可用整数矩间按对数凸性上包。程序使用原有的 [sector](../six_j/cubic_cost.py) 和 [gmoment](../force_mode/group.py)。分析没有假设 $Z_f,C$ 相互独立。

## 3　多个项共享一个位移方向分布

令 $h=\min(B,2x)$。优先选取上节可行的 $\theta\le h$。$B=0$ 时直接按 $P_r^x$ 估价。对 $B>0$，定义
$$
 z=w^2/s^2,\qquad \rho_j=S_j^2/w^2,\qquad
 \kappa=T/w^2,\qquad d\nu_r=s^{r-2}T\,d\Pr/Q_r.
$$
零分母且相应贡献为零处任意定义。$\nu_r$ 的质量不超过一。把位移积分的 $1/x$ 次幂按 $s^r$ 和 $s^{r-2}T$ 拆开，用 Hölder 得位移块的范数至多为
$$
 P_r^{x-h/2}Q_r^{h/2}
 \left[
 \int (1-z)^{A/h} z^{(B-h)/h}
       \frac{\prod_j \rho_j^{q_j/h}}{\kappa^{(h-\theta)/h}}\,d\nu_r
 \right]^{h/2}.
$$
具体地，先对 $s^m (1-z)^{A/2}z^{B/2}\kappa^{\theta/2}\prod \rho_j^{q_j/2}$ 取 $1/x$ 次幂，其中分出 $(s^r)^{1-h/(2x)}(s^{r-2}T)^{h/(2x)}$，余下正是方括号内函数的 $h/(2x)$ 次幂。$h=2x$ 时无需 Hölder。

用 $\rho_1\le1-\rho_2-\rho_3$ 及 $\kappa\ge9+9\rho_2+36\rho_3$，写 $\rho_2=t(1-y),\ \rho_3=ty$。每项的被积函数由
$$
 f(z,t,y)=
 \frac{z^{(B-h)/h}(1-z)^{A/h}t^{(q_2+q_3)/h}(1-t)^{q_1/h}
        y^{q_3/h}(1-y)^{q_2/h}}
 {(9+t(9+27y))^{(h-\theta)/h}}
$$
控制。给每项任取正数 $\lambda_j$。固定 r 的合计由切线和一次三维极大值控制，
$$
 \sum_j c_j(\nu_r f_j)^{\alpha_j}\le
 \sum_j (1-\alpha_j)c_j\lambda_j^{\alpha_j}+
 \sup_{[0,1]^3}\sum_j \alpha_j c_j\lambda_j^{\alpha_j-1} f_j,
 \qquad \alpha_j=h_j/2.
$$
$c_j$ 包含全部组合数、高斯范数、壳尺寸及括号外位移矩。使用 $\nu_r$ 的质量不超过一且各系数非负。

[pricing.py](pricing.py) 只按单项上端建议 r 和 $\theta$。该单项上端用各壳平方长的加权算术几何平均。若 $n>0$，程序选 $h-\theta\le n$，有
$\prod S_j^{q_j}\le w^{n-h+\theta}T^{(h-\theta)/2}\prod(q_j/n)^{q_j/2}K_j^{-(h-\theta)q_j/(2n)}$。
若 $n=0$，用 $w^2\le T/9$。再在 $u^2+w^2=s^2$ 上求单项最大。回执 individual 是这一逐项半径，尚未加高斯中心。[params.py](params.py) 以浮点格建议切点，不用于验收。

[check_dir.py](check_dir.py) 读入十进制有理切点，验证正性和幂次范围。沿用[原角向盒脚本](../six_static2/check.py)的幂比较和向外舍入。每个 $x^a(1-x)^b$ 在 $a/(a+b)$ 向当前区间剪裁处取最大值。分母底数取二进制端点并向下舍入，再下取到 $1/8$ 的格点，保留已证明的下界 9。所有上包的正实幂由整数幂比较复核。对乘积与和向上取相邻二进制浮点数，比较上端向下舍入。超出建议值的盒继续对半细分，最后核实全部叶盒通过及满二叉树计数。参数文件中的 objective 不进入证据，cap 另留 4% 裕度，独立以覆盖复核为准。

## 4　复算

在仓库根目录运行

~~~text
python -B -X utf8 goal03_dynamic/mark_drift/check_dir.py
python -B -X utf8 goal03_dynamic/mark_drift/forward.py
~~~

分别对照 [checked.json](checked.json)、[forward.json](forward.json)。后者重用同一核枚举，在当前进程内只更换 D 行的二次系数。候选角向参数可分别用 params.py 和 forward.py propose 产生，对应 params.json 与 forward_params.json。复核无需重新搜索。没有新轨迹、辅助抽样、确认集访问或原时间步替代。连续稳态的同刻控制不包括从原准备律和离散步长转移的误差。各个区间仍跨零，此处没有建立原有符号传播余项的充分精度。
