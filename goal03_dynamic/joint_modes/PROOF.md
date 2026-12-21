# 晚端三腿相位平均的联合方向上界

在原主动三维有限盒连续稳态，固定 [six_j](../six_j/PROOF.md) 的标记槽 $i=a,d,c$ 和同向复平均 $J_i$，给出以下 $\mu(Y^L J_i^2)$ 上端。$Y=X_0-.824$，重复 d 的两个标记一律各计一次。

| $L$ | $i=a$ | $i=d$ | $i=c$ |
|---|---:|---:|---:|
|6|.000577969|.000847459|.006829155|
|8|.004686858|.006622239|.052251514|

取 $L=6$ 可将 [strong_score/units](../strong_score/units.py) 的第一个 a 晚端价格从 .78610 降至 .62058 以下。固定原时间核与其他价格，此表只替换晚端不含滞后的静态因子。它不能约束全部传播扇区，更不能单独给出余项符号。

## 1　真实生成元给出的共享预算

取 [burn_stein](../burn_stein/PROOF.md) 同一稳态 Stein 耦合的位移 $W$，写
$$
s=\|W\|,\quad w=\|W_\perp\|,\quad x=w^2/s^2,\quad T=\langle W,KW\rangle,\quad v=T/w^2 .
$$
零分母时置 $x=0$ 或 $v=9$。依壳次序 $K_l=9,18,45$ 写 $S_l=\|W_{K_l}\|$。置 $y_l=S_l^2/w^2$，把未用的剩余份额归到最低壳 $l=0$，使 $\sum y_l=1$、$S_l^2\le w^2y_l$、$\sum K_l y_l\le v$。若 $w=0$，只取 $y_0=1$。

对每个偶阶 $p=2,\ldots,14$，令 $R_p$ 为上游 [transfer.json](../burn_stein/transfer.json) 的 s 列 p 次幂。定义非负测度
$$
 \int f\,d\rho_{pl}=E[s^p y_l f(x)]/R_p .
$$
于是 $\sum_l\int b_l(x)\,d\rho_{pl}\le1$ 同时适用于以下全部 $b$。程序中的预算和参数直接来自上游有理表。
* $b_l=1$。
* $b_l=R_p x^j/A_{pj}$ 或 $R_p K_l x^j/B_{pj}$，$A,B$ 分别是 steps[j] 的 moment 与 gradient，控制 $E[s^p x^j]$ 和 $E[s^p x^j v]$。
* 对 [strong_angular](../strong_angular/PROOF.md) 的每个支持对 $(X,Y_*)$，$b_l=R_p/X+R_p K_l x/Y_*$。这是 $E s^p/X+E s^{p-2}T/Y_*\le1$ 的推论。

## 2　逐项计算，联合估价

从 [cubic_cost.py](../six_j/cubic_cost.py) 的同向平均平方展开开始。单项位移因子为 $|W_0|^i\prod S_l^{u_l}$，$m=\sum u_l,\ n=i+m$。选有理 $r\in[2,14]$，$q=n/r\le1$。按 $1/(1-q)$ 估高斯因子，保留原高斯相位平均、重复腿重数与二项式系数。$q=1$ 时只允许纯位移项，$q=0$ 只付原高斯项。

设 $q>0,\ h=m/(2q),\ g=i/(2q)$。位移 $1/q$ 范不超过
$$
 \left(E s^r x^h(1-x)^g\prod_l y_l^{u_l/(2q)}\right)^q .
$$
若 $r$ 为两个相邻偶阶 p 的凸组合，先对 $s^r$ 作对数凸插值，角度因子原样进入每个 p。对固定 p 定义 $L_l(h,g)=\int x^h(1-x)^g d\rho_{pl}$，$L_*=\sum_lL_l$。位移括号内以 p 代 r，再除 $R_p$ 后的上端为

* 若 $h\ge1$，记 $t_l=u_l/m$，有
$$
 \left(\prod_l t_l^{t_l(h-1)}\right)\prod_l L_l(h,g)^{t_l}.
$$
由加权算术几何平均 $\prod y_l^{t_l}\le\prod t_l^{t_l}$ 付掉 $h-1$ 次幂，其余一次由 Hölder 得到。
* 若 $0<h<1$，必有 $m=1$，唯一位移壳为 l。对 $xy_l$ 与 $(1-x)^{g/(1-h)}$ 作 Hölder，取 $L_l(1,0)^h L_*(0,g/(1-h))^{1-h}$。
* 若 $h=0$ 直接取 $L_*(0,g)$。

每个单项上界现为 $a\prod L_z^{\beta_z}$，其中 $\beta_z\ge0,\ \sum\beta_z=q$。对任意正锚 $\theta_z$，加权算术几何平均给出上界
$$
 a\prod\theta_z^{\beta_z}
 \left(1-q+\sum_z\beta_z L_z/\theta_z\right).
$$
这一步保留了不同项在同一 p 上的角度资源竞争。未假定各个 p 的测度可独立实现，逐 p 求上包是放宽。

## 3　有限有理证书

所有切线相加后，对每个 p 只需上包 $\sum_l\int f_l d\rho_{pl}$。取原预算 $b_{tl}$ 的非负乘子 $\lambda_t$。把 $[0,1]$ 以 $(j/160)^2$ 分格，各格 $[a,b]$ 中将每个 $x^h(1-x)^g$ 用峰点 $h/(h+g)$ 裁到此格的值向上包住，常数项直接取 1。相应预算均非减，在 a 处取值。若所有格、所有 l 的上包减 $\sum_t\lambda_t b_{tl}(a)$ 的正部最大为 $\epsilon$，则整个 p 的费用至多 $\sum_t\lambda_t+\epsilon$，因为总质量不超过 1。有限分格不丢弃任何方向或尾部。

[directions.py](directions.py) 从头重构每项、幂及乘子成本，不依赖浮点最优性。数值使用有理数与上游有保护的单边幂，定点正积在 $10^{-21}$ 处向上进位。仓库根运行

~~~powershell
python -B -X utf8 goal03_dynamic/joint_modes/directions.py
~~~

与 [checked.json](checked.json) 核对。键为 slot 和 L 的拼接，slot 依 $a,d,c$ 取 0、1、2。把 upper 视为十进制有理数，与原晚端 $j=6-L/2$ 的静态因子取小。可选运行以下提议程序，浮点搜索只选择 [anchors.json](anchors.json) 的指数、切点与非负乘子。

~~~powershell
python -B -X utf8 goal03_dynamic/joint_modes/propose.py 06 16 26 08 18 28
~~~

本表没有轨迹抽样、初态替换、时间离散或动力学级数截断。它继承上游静态矩证明的适用范围，并不改变冻结数据上的抽样、截断、初态、时间步四项验收。
