# 有界权的定向估计与 Hodge 势比较的限制

原三维连续稳态下，**仅为当前 80 个方向定价，足够的剩余密度能量比可以放宽到 .96511912 以下**。这个比值尚未证得。另一种做法把直接密度估计中的高斯改为 Hodge 势加权，再用全局上确界比较多项式。下文排除了该做法的一整族。没有排除使用同一势并实际计算特定方向加权矩的做法。

## 1　截顶变换

沿用 [density_form](../density_form/PROOF.md) 的正算子 $A=-\Delta+QY\cdot\nabla$，$D=B+QY$，高斯负散度 $\delta_\gamma$，$V=\delta_\gamma D/2$。记 $r=d\mu/d\gamma$，$F=2A^{-1}V$ 取零均值，$C=\nabla F$，$U=D-C$。于是 $AF=2V$，$\delta_\gamma U=0$。这里 F 对应上游 h。特别地，对任意适用的标量函数 G，
$$
 \gamma[G(F)\, C\cdot U]=0                                                     \tag{1}
$$
由对 G 的原函数分部即得。

令 $f$ 满足 $Af-\delta_\gamma(Df)=\delta_\gamma R_0$。用有界 Lipschitz 函数 $\Phi(F)$，写 $\theta=\Phi'(F)$，$z=e^{-\Phi/2}f$。将 $e^{-\Phi}f$ 代入弱方程。两次梯度的配对消去交叉项，$z\nabla z\cdot D$ 分部为 $Vz^2$，得到
$$
 \mathcal E(z)=\gamma V_\Phi z^2+
  \gamma e^{-\Phi/2}R_0\cdot(\nabla z-\tfrac12\theta C z),\qquad
 \mathcal E(z)=\gamma|\nabla z|^2 ,
$$
$$
 V_\Phi=V-\tfrac14\theta(2-\theta)|C|^2-\tfrac12\theta C\cdot U.               \tag{2}
$$
无需 $\Phi''$。上游已证 $r,\nabla r$ 乘任意多项式均在高斯二范内，故有界截顶可先截空间大球再用弱链式法则。下文把 $\Phi=\lambda F$ 也纳入**必要条件**分析时，只在对应加权范数有限且分部成立的前提下讨论。这类无下截顶的变换有可能放大原密度远尾，没有直接断言其分部合法。

## 2　只取实际多项式的有限投影

采用 [density_flow 的当前有理方向](../density_flow/directions.json)。令 R 为 [cubic_control](../cubic_control/PROOF.md) 的 80 项加 102 个零均值控制，均按 $10^{-6}$ 放大后的单位。写 $\bar R=R-\gamma R$。[directional.py](directional.py) 对所有 234,894 个非常数轨道合并后重算
$$
 \gamma R\ge-.485653979516543,\quad
 \gamma FR\ge.0241099179680588,\quad
 M=\|\bar R\|_2\le4.87285840410046,\quad
 N=\|A^{-1/2}\bar R\|_2\le.399400424368293.                                 \tag{3}
$$
范数在 $\gamma$ 下计算。轨道 H 的贡献为 $t_H^2w_H$，对于 $N^2$ 再除以槽频率和。每个前者上取整至 $10^{-36}$ 后用有理数累加。$t_H$ 是整个轨道平均的系数。若 $f_n(H)$ 是 F 的 n 阶**有序**对称系数，则 $\gamma FR$ 只需 $n\le4$，每个轨道贡献 $t_H n! f_n(H)/\prod_{i\in H}q_i$，因为重数阶乘和轨道大小都已相消。原系数区间误差在 $\gamma$ 下的二范不超过 $10^{-20}$，对交叉项另乘 $\|F\|_2$ 支付。

取 $a=.74$，$f=r-1-aF$，则 $\gamma f=0$。按[一次 Poisson 修正](../density_form/PROOF.md) 第 4 节，(2) 中可取
$$
 R_0=(1-a)C+aFC+a\iota_C H_*,\qquad \gamma|R_0|^2<.566994621283 ,
$$
$H_*$ 是 Hodge 二形式。因 $r=1+aF+f$ 且控制不改变实际期望，加上[已知部分](../signed_caps/checked.json) $\delta=9.08986377087518796$，得到
$$
 \delta+\mu R\ge \underbrace{\delta+\gamma R+a\,\gamma FR}_{\ge8.62205113065500}
                  -N\sqrt{\mathcal E(f)} .                                 \tag{4}
$$
这一步只把 f 沿 $A^{-1}\bar R$ 的能量投影拿来配对。即使只证这个投影的范数小于式 (4) 中的余量除以 N，结论也成立。不需要对整个 r 的二范定价。

未倾斜时取 $\Phi=0$。若仅对该 f 有 $\gamma V f^2\le\eta\mathcal E(f)$，则 $\sqrt{\mathcal E(f)}\le\|R_0\|_2/(1-\eta)$，因此
$$
 \eta<.96511912285791555
$$
是足够条件。这里并未证明该假设，也没有要求它对所有中心化函数成立。

### 截顶后的另一个充分条件

设 $|\Phi|\le c$，$d=e^{c/2}-1<1$，$b_*>0$。由于 $\gamma e^{\Phi/2}z=0$，有 $|\gamma z|\le d\|z\|_2$。高斯 Poincaré 给
$\|z\|_2\le\sqrt{\mathcal E(z)/(m(1-d^2))}$，$m=2.974$。将 $\gamma f\bar R$ 写成 $\gamma z\bar R+\gamma(e^{\Phi/2}-1)z\bar R$，式 (4) 的扣减项因而可换成
$$
 \left(N+\frac{d M}{\sqrt{m(1-d^2)}}\right)\sqrt{\mathcal E(z)}.
$$
若仅对当前 z 具备
$$
 \gamma (V_\Phi+b_*\theta^2|C|^2/4)z^2\le\eta\mathcal E(z),                 \tag{5}
$$
记 $H=\|\theta C z/2\|_2,\ G=e^{c/2}\|R_0\|_2$，由 (2) 得
$(1-\eta)\mathcal E(z)\le G\sqrt{\mathcal E(z)}+GH-b_*H^2$。完成平方得
$$
 \sqrt{\mathcal E(z)}\le
 \frac{G}{2(1-\eta)}\left(1+\sqrt{1+(1-\eta)/b_*}\right).
$$
取 $b_*=1/4$。[回执](directional.json) 给 $c=.02,\eta=.958$ 时的条件余量大于 $.562486$，$c=.1,\eta=.94$ 时大于 $1.030946$。程序用指数 Taylor 正项和及两倍下一项上包。式 (5) 增加的平方项保留在假设中。此处不声称截顶会自动满足 (5)。

## 3　直接改权并用全局上确界的障碍

本节使用 $f=r$，故 (2) 中 $R_0=0$。固定 $\Phi(0)=0$，$0\le\Phi'\le1$。考察以下特定证明办法。

1. 先对非负函数证 $\gamma V_\Phi v^2\le\eta\mathcal E(v)+B\gamma v^2$，$\eta<1$，从而只用 $\mathcal E(z)\le k\gamma z^2$，$k=B/(1-\eta)$。
2. 用高斯 Poincaré 和归一 $\gamma z e^{\Phi/2}=1$ 的均值与协方差 Cauchy 上界求出 $\gamma z^2\le H_0$。明确地，令 $A_0=\gamma e^{\Phi/2}$，$B_0^2=\operatorname{Var}_\gamma e^{\Phi/2}$，$p=k/m$。取
$$
 H_0=\big(A_0\sqrt{1-p}-B_0\sqrt p\big)^{-2}
$$
若 $0\le p<1$ 且括号为正，否则不给有限数值。因为 $\gamma z\ge\sqrt{(1-p)\gamma z^2}$ 且 $\operatorname{Var}z\le p\gamma z^2$，此上端有效。更大的价格也在下文排除范围内。
3. 对所需多项式使用权乘子上界 $M_0=\sup e^\Phi$。即使只取 R 这一个方向，并先允许减任意常数 t，再作 Cauchy，也只有
$$
 \mu R \ge t-\sqrt{H_0 M_0}\,\sqrt{\gamma(R-t)^2}.
$$
在 t 上取最优右端，恰为 $\gamma R-\sqrt{H_0 M_0-1}\,\|\bar R\|_2$。因此按[正定必要条件](../cubic_control/gram.json)，要保住当前 80 项的余量必须有
$$
 H_0 M_0<1+(1.7684532586)^2<4.13.                                        \tag{6}
$$

### 小斜率

对 $v=|1+tF|$，$t=3/4$，记 $E=\gamma|C|^2,\ K=\gamma F|C|^2,\ N_2=\gamma F^2|C|^2,\ s=\gamma F^2$。用 (1) 消掉交叉项，用 $\delta_\gamma C=2V$ 分部。若 $0\le\theta\le l=.22$，
$$
 \gamma V_\Phi v^2-\mathcal E(v)\ge
 tE+t^2K-t^2E-\tfrac14 l(2-l)(E+2tK+t^2N_2)>.0288082.
$$
绝对值不改能量，可平滑逼近。[四节点高斯图](../density_form/checked.json) 中对应 h_energy、graphs.cross、graphs.energy、h_norm2 依次给 E、K、$N_2$、s 的双侧端点。上式迫使
$$
 k\ge t^2 E/(1+t^2s)>2.33959756,\qquad H_0 M_0\ge(1-k/m)^{-1}>4.687876 .
$$
这里使用 $M_0\ge A_0^2$。与 (6) 冲突。

### 大斜率未截顶以及一类较高的截顶

F 的线性、二次、四次 Wick 核依次为 $e_0,e_1/2,-1/24$。三次有序核为
$$
 \frac{\sum_{i=1}^3 q_i (\sum_{j=1}^3 K_j-2K_i)}{300\sum_{i=1}^3 q_i}-\frac{.824}{6}.
$$
取一个实场 $Y_0=-2.545$、全部 12 条 $K=72$ 的 Fourier 腿均为 $.895$、其余为零。三阶的 Wick 缩并只留零模，四阶用完整场的平方卷积，均保留比较高斯的全部 123 个方差。精确代入得 $F>6.60785456$。这是点态试探，未抽样。F 的最高次为 $-\int Y^4/24$，所以上确界 $S$ 有限。

对 $\Phi=\lambda F$，$\lambda\ge .22$，由 Taylor 积分余项对 $x\le S$ 的单调性，
$$
 \gamma e^{\lambda F}\le1+\frac{e^{\lambda S}-1-\lambda S}{S^2}s.
$$
因此 $H_0 M_0\ge M_0/\gamma e^\Phi\ge(e^{-.22\cdot6.6}+s/6.6^2)^{-1}>4.251638$。与小斜率一起，排除了全部 $0\le\lambda\le1$ 的直接路线。

对一般单调 1-Lipschitz 的 $\Phi$，若 $d_0=\sup\Phi\ge1.6$，用 $\gamma\Phi\le\gamma F_+\le\sqrt{s}/2<.11,\ \gamma\Phi^2\le s$，同理得到
$$
 \frac{\gamma e^\Phi}{M_0}\le1.11e^{-d_0}+s\int_0^1 t e^{-td_0}\,dt .
$$
右端在 $d_0=1.6$ 最大，倒数超过 $4.291628$。计算用指数的 18 阶 Taylor 多项式作下端。这些判断没有排除斜率较陡而截顶较低的势、实际计算加权多项式二矩、针对 z 单独证明的形式界，或第 2 节的已减去响应的估计。

## 复算及范围

~~~powershell
python -B -X utf8 goal03_dynamic/density_tilt/check.py
python -B -X utf8 goal03_dynamic/density_tilt/directional.py
~~~

对应 [checked.json](checked.json) 和 [directional.json](directional.json)。全程使用原连续稳态与已有高斯核。没有新增轨迹或辅助抽样，也没有给物理初态和时间步作新估计。投影外静态项、其余动态项及 Gate D 均未解决。
