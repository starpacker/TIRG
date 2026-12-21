# 单模力的独立分箱核验与新矩上端

对原连续主动稳态，取 $D_i=B_i+q_i X_i$，$U_{f,i}$ 为高斯散度自由流，$R_i=D_i-2 U_{f,i}$，$U=(X_0-.824)^2+.115\|X_\perp\|^2$。使用新 Stein 耦合及同一联合生成元的投影矩。全文 $G=Z-.824e_0,\ W=X-Z,\ \xi=|G_0|,\ V=\|G_\perp\|,\ u=|W_0|,\ w=\|W_\perp\|,\ s=\|W\|,\ T=W\cdot KW$。

## 1　反查有序核与动量分箱

[原分箱证明](../force_mode/PROOF.md)中合并不同高斯阶时，两份核只按共同动量相连。为反查这一条件，[kernels.py](kernels.py) 从输出频率 i 与被收缩的腿重构每个标签。先枚举非零输入条数 l 及其有序元组，最后一个输入由动量守恒补足。取核总次数 n，向前 b 个非零位移、余下 d 个非零高斯，再在 $n-l$ 个零槽中放入 a 个位移和 c 个高斯。重数为
$$
 \binom nl\binom lb\binom{n-l}a.
$$
二次核分别取
$$
 h(j,k)=\frac{(K_j-K_i)q_j+(K_k-K_i)q_k}{50(q_i+q_j+q_k)},\quad
 f(j,k)=-.412+(K_j+K_k-K_i)/100
$$
及 $f-2h$，对应 $U_f,D,R$。一次核与三次核仅在 $D,R$ 中出现，一次核扣去非零高斯的三次收缩，未扣去零模的收缩。二次项的完全收缩因 $i\ne0$ 消失。没有丢弃跨组项。

记非零高斯收缩 h 对，集合 J 为第一份核的最后 h 个输入。无位移时，共用槽为输出 i 与 J，分箱标签恰为 $i-\sum J$。有位移时，矩阵 $MM^*$ 对最后一个位移列 v 求和，共用槽为 v 与 J。这时标签恰为 $-v-\sum J$。这两个式子同时证明两点。一是两份核的标签必相等，第二份采用共轭，按未取共轭的标签比对。二是同一标签也由各自的自由指标决定，故不同标签的自由张量正交。Cauchy 只作用于共享槽，在自由高斯腿对称化之前即可求和得到核范数上界。

重建的未加权全部字典与上游一致，因而包括每个 $K$ 乘积的权重依据。在 $\theta=0$ 下另取 48 个带符号轴置换，显式展开每个标签的方向概率，不用轨道压缩的范数公式。逐组逐阶与上游比较，每个壳 $D,R$ 各有 126 对贡献，$U_f$ 有 13 对。交叉二矩的根式与取小亦逐项检查。原 R 和 $U_f$ 的 24 个均方根上端逐位复现，见 [kernels.json](kernels.json)。在当前 Python 进程内给原二次核函数额外注册 D，原有 R 和 $U_f$ 保持不变，磁盘上未改动上游。

## 2　混合位移矩

对偶数 $r=2,\ldots,14$，定义
$$
 P_{r,j}=E s^{r-2j}w^{2j},\qquad
 Q_{r,j}=E s^{r-2j}w^{2j-2}T\quad(j\ge1).
$$
$P_{r,0},Q_{r,1}$ 来自[投影耗散](../stein_diss/block.json)，$P_{r,1}\le Q_{r,1}/9$。更高 j 用[非零模混合矩](../stein_perp/checked.json)的 steps[j].value 及[梯度混合矩](../stein_perp/weighted.json)的索引 $j-1$。$Q_{r,2}$ 另取[单模径向](../stein_leg/checked.json) TV2 行的较小值。每个 $P_{r,j}$ 还可取 $Q_{r,j}/9$。同一耦合的联合生成元对各阶多项式同时成立，故这里的取小不会把不同耦合的位移拼接。

考虑位移因子 $u^A w^{B-\theta}T^{\theta/2}$，$m=A+B>0$，$x=m/r\le1$，$h=\min(x,B/2)$，$\theta\le2h$。先用 $T\ge9w^2$，得到
$$
 u^A w^{B-\theta}T^{\theta/2}
 \le 9^{\theta/2-h}u^A w^{B-2h}T^h .
$$
若 $h<x$，右侧对 $T$ 用 $Q_{r,1}^h P_{r,0}^{x-h}$，因为此时 $B=2h$。若 $h=x$，分配非负 $\beta_j$ 使 $\sum\beta_j=x,\ L=B-2\sum j\beta_j\ge0$，则
$$
 \|u^A w^{B-\theta}T^{\theta/2}\|_{1/x}
 \le 9^{\theta/2-x}
 \left[\prod_j Q_{r,j}^{\beta_j}\right]
 \left(\frac A{A+L}\right)^{A/2}
 \left(\frac L{A+L}\right)^{L/2}.
$$
这里在 $u^2+w^2=s^2$ 上极大化剩余幂，随后 Hölder。零次因子全取 1。$\theta=0$ 时另以 $P_{r,j}$ 代替 $Q_{r,j}$，从 j=0 起分配，免去 9 的幂。程序取单点或相邻两阶间的显式有理组合。$m=0$ 时位移因子为 1。

对每个 $U^j$ 使用 $[(\xi+u)^2+.115(V+w)^2]^j$。群平均之后对两组作 Cauchy，用原来的 $Z_F,Z_{F'}$ 及同一单项式的 $\xi^g V^\ell$ 分配。两个组的非零位移条数均正时，各支付 $x$ 条梯度腿；仅一组正时，该组支付 $\min(1,2x)$。还对每组的对角项分别取最优 r，所得两项几何平均是交叉项的另一个上端。非对角项按二倍加入。新加的 $j=4$ 项在原脚本允许的高斯阶次不足时，使用下一节的逐轴对数凸插值。

## 3　同一物理模的三次与四次矩

固定组 F 和位移分配 $\theta_F$，其壳均方根由
$$
 L_F\le u^a w^{b-\theta_F}T^{\theta_F/2}\sqrt{Z_F}
$$
控制。幂次 p 取 3 或 4。对固定权 $\xi^g V^\ell u^i w^t$，置 $A=pa+i,\ B=pb+t$，令 $\theta_F=2x/p$ 若 $b>0$，否则为 0。上一节使用 $\theta=p\theta_F$。高斯部分支付
$$
 \|\xi^g V^\ell Z_F^{p/2}\|_{1/(1-x)} .
$$
按三变量正矩的对数凸性，将 $\xi,V,Z_F$ 的目标指数分别按相邻整数、相邻偶数、相邻可用阶插值。矩阵 HS 范数 $Z_F$ 只采用偶阶。每个角点用原有正常序图上界精确积到所需阶，超过储备的阶次只弃该候选；$x=1$ 只容许纯常数。此处不使用三个高斯量的独立性。

由群平均和复共轭，$n_K$ 条有向腿仅有 $n_K/2$ 个不同幅度。壳 p 次均值满足
$$
 \frac1{n_K}\sum_{i:K_i=K}|F_i|^p
 \le(n_K/2)^{p/2-1} L_F^p .
$$
所以从壳二矩推到高次矩时需支付集中因子。在没有非零高斯腿且 $b\ge2$ 的情形，原卷积 Cauchy 本已逐输出成立，免此因子。对固定权在各组间作 Minkowski，再乘权的展开系数求和，即 [high.json](high.json)。

[single.py](single.py) 对有非零高斯腿的组再做一次逐输出估计。原始输出仅取一个 i，不在动量分箱时旋转方向。这时直接用未平均的同标签系数平方和，图论证与上一节一致，省去集中因子。单组权保持立方群不变，因此群均值估计与单输出估计能对同一物理积分取小。显式单输出方法无需假设不同相机方向独立。最终记录在 [high2.json](high2.json)。这是以同一组、同一权逐项取小，三次和四次项都给幂矩本身。

## 4　复算

运行下列命令，以标准输出分别核对 kernels.json、rms.json、high.json、high2.json。

~~~text
python -B -X utf8 goal03_dynamic/force_review/kernels.py
python -B -X utf8 goal03_dynamic/force_review/cross_new.py
python -B -X utf8 goal03_dynamic/force_review/weighted_force.py
python -B -X utf8 goal03_dynamic/force_review/single.py
~~~

[rms.json](rms.json) 中每个壳的 R、U、D 分别给 $\sqrt{\mu U^j|R_i|^2}$、$\sqrt{\mu U^j|U_{f,i}|^2}$、$\sqrt{\mu U^j|D_i|^2}$，$j=0,\ldots,4$。下面高次矩按壳列向上舍入。

| K | $\mu \lvert D_i\rvert^3$ | $\mu U\lvert D_i\rvert^3$ | $\mu U^2\lvert D_i\rvert^3$ | $\mu \lvert D_i\rvert^4$ | $\mu U\lvert D_i\rvert^4$ |
|---:|---:|---:|---:|---:|---:|
| 9 | 16.629 | 91.564 | 833.366 | 441.706 | 4654.208 |
| 18 | 12.095 | 64.446 | 578.851 | 308.572 | 3369.485 |
| 45 | 6.848 | 35.992 | 322.110 | 157.632 | 1841.795 |

以上只处理比较耦合中的静态权，未加入辅助样本、轨迹或确认数据。没有按时间积分，也未把原准备律与连续稳态等同。该上端不判定反向漂移偏差的符号。
