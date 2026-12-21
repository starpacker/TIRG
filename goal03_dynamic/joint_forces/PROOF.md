# 相机漂移与零至两条同刻场腿的联合估价

原三维连续模型中，传播双漂移支路需要一个时刻的正向力 $D_j=B_j+(K_j+2.974)X_j$ 与原相机单模乘积的绝对矩。这里只估计该因子，另一时刻的反向漂移与物理传播仍由上层支付。取
$$
 U=(X_0-.824)^2+.115\|X_\perp\|^2,\qquad a=(1,0,0),\quad c=(1,2,0),\quad d=(-1,-1,0).
$$

程序标签与真实稳态期望逐一对应。

| 标签 | 目标 | 用途 |
|---|---|---|
| 2ij2 | $\mu U^2\lvert D_j X_k X_l\rvert^2$ | 从 acdd 移去 i 和 j，余下 k 和 l |
| 3jk1 | $\mu U\lvert D_j X_k\rvert^3$ | 一条同刻场腿 |
| 4j1 | $\mu U\lvert D_j\rvert^4$ | 无同刻场腿 |

例如 2ad2 的其余腿是 c,d，2ac2 的其余腿都是同一 d。这里没有含入时间核，也无外部微分重数。键中第一个整数为指数 p，末位为 U 的次数。与 [strong_score](../strong_score/force.json) 的 two、one 和 high 可逐个取小。

在已选 15 组中，新上端均优于该对照表。以下各行同组次序一致，各价格都保留完整 p 次幂。

| 标签 | 新上端 | 旧上端下降比例 |
|---|---|---:|
| 2ad2、2ac2、2da2、2dc2、2dd2 | .384066、1.371502、.403766、.889039、.580609 | 23.4% 至 34.8% |
| 3dd1、3da1、3ca1、3dc1、3ad1、3ac1、3cd1 | 14.131575、29.128667、17.695158、3.465898、15.812319、4.448211、7.487112 | 17.8% 至 24.5% |
| 4a1、4d1、4c1 | 891.909159、643.154732、326.050039 | 14.5% 至 16.9% |

## 同一生成元对所有方向的预算

取 [joint_modes](../joint_modes/PROOF.md) 的同一耦合与记号。此次需要 $v=T/w^2$ 的等式，故保留四个价格 $K_l=(9,18,45,81)$。先取三个相机壳的 $S_l^2/w^2$。对每个剩余壳 $K\in[9,81]$ 的份额按 $(81-K)/72,(K-9)/72$ 分给第一、第四组。若 $w=0$ 则全部给第一组。于是
$$
 \sum_l y_l=1,\qquad S_l^2\le w^2 y_l\text{（相机三壳）},\qquad \sum_l K_l y_l=v.
$$
四组同时适用 joint_modes 的全部角向预算和同一支持线。由 $\rho_{rl}$ 定义 $L_l(h,g)$，记 $L_*=\sum L_l,\ L_K=\sum K_l L_l$。

## 单个漂移组的有标记位移

复用 [pair_force](../pair_force/PROOF.md) 和 [force_review](../force_review/REVIEW.md) 的原高斯核及绝对上包。先展开
$[(|G_0|+|W_0|)^2+.115(\|G_\perp\|+w)^2]^n$ 和每一显式场腿的 $(|G_k|+|W_k|)^p$。按力中的零位移 a、非零位移 b、是否有非零高斯腿分组。若无非零高斯腿而 $b=1$，显式取出 $W_j$，恢复原壳因子 $n_{K_j}^{p/2}$，再令 b 为 0。所需的高斯价格对 $p=2,3$ 分别来自 measure.gx 和 one.gaussian。$p=4$ 用 weighted_force.gauss，对随机组可在单一输出与全壳平方根之间取小，后者保留集中因子 $n_{K_j}/2$。这次取小只对不含其他显式相机腿的随机组使用。

令 $m_l$ 为显式位移在相机各壳上的幂数，$M=\sum m_l$。高斯与位移的 Hölder 指数取 $1/(1-q),1/q$，其中
$$
 A=i+pa,\qquad B=t+pb+M,\qquad q=(A+B)/r,\qquad r=2,4,\ldots,14 .
$$
$i,t$ 为展开 U 引入的零模位移和非零位移长度的次数。限 $0\le q\le1$，$q=0$ 只付高斯，$q=1$ 只用于高斯常数。取 $e=\min(M,2q)$，另可取 0。若 $b>0$，置 $\theta=(2q-e)/p$，否则为 0。原核给出位移因子
$$
 |W_0|^A w^{B-M-p\theta} T^{p\theta/2}\prod_l |W_{k_l}|^{m_l}.
$$
在给定位移后的整个立方群上取 $1/q$ 范，显式单模幂可由 $\prod S_l^{m_l}$ 乘
$$
 H=2^{-M/2}\min_{I\ne\varnothing}
 n_I^{-\min(q,\min_{l\in I}m_l/2)}
$$
支付。I 遍历出现的不同标记壳，$n_I$ 是公共群作用下无向元组的个数。$M=0$ 时 $H=1$。这个界直接来自 [pair_force 的条件方向证明](../pair_force/PROOF.md)，保留同一 d 的重复幂。

写 $h=B/(2q),\ g=A/(2q),\ c=p\theta/(2q)$，$\eta=\min(1-c,M/(2q))$。若 $M>0$，令 $\nu_l=m_l/M$，否则省去全部标记腿。群平均后再取位移 $1/q$ 范，余下积分为
$$
 H\left(E s^r x^h(1-x)^g v^c\prod_l y_l^{m_l/(2q)}\right)^q.
$$
此处取上界。先由加权算术几何平均 $\prod y_l^{\nu_l}\le\prod \nu_l^{\nu_l}$ 支付 $M/(2q)-\eta$ 次。再以权 $c,\eta\nu_l,1-c-\eta$ 作 Hölder，所得上端为
$$
 H R_r^q \prod_l \nu_l^{\nu_l(M/2-q\eta)}
 \left[L_K^c\prod_l L_l^{\eta\nu_l} L_*^{1-c-\eta}\right]^q.
$$
所有 L 都用同一 $(h,g)$。这一步同时约束零模、三壳与梯度耗散，避免为不同单项分别取最坏方向。

## 非负切线证书

对每个固定的 U 与显式腿单项式，令 $A_f$ 为各漂移组的 p 次价格上包。先按加权 Minkowski 合并，再用任意正有理数 $r_f$ 控制
$$
 (\sum_f A_f^{1/p})^p
 \le (\sum_f r_f)^{p-1}\sum_f A_f/r_f^{p-1}.
$$
各 $A_f$ 是非负单项式，指数和 $q\le1$。代入 [joint_modes 的正切线](../joint_modes/PROOF.md)，乘展开系数，在全部组和单项式上求和，便可对每个偶阶 r 的共享测度一次应用支持线。程序选 $r_f$ 为锚点值 p 次根的向上有理近似，在分母中仍使用同一有理数。四个方向桶和全部 160 个连续区间逐格检查，最大正残差由总质量不超过 1 支付。

运行以下命令，将主程序输出与 [force_checked.json](force_checked.json) 核对。默认只重算实际使用的高斯图。未选的项只有方向标签，不计入任何选中值。加 --full 可重建全部备选。二者使用相同正有理锚、指数和非负乘子，均在 [force_anchors.json](force_anchors.json)。

~~~powershell
python -B -X utf8 goal03_dynamic/joint_forces/force_modes.py
python -B -X utf8 goal03_dynamic/joint_forces/force_modes.py --full
~~~

可选的浮点搜索如下，搜索本身不提供上界。

~~~powershell
python -B -X utf8 goal03_dynamic/joint_forces/force_propose.py 2ad2 4d1 3dd1 2ac2 2da2 2dc2 2dd2 4a1 4c1 3da1 3ca1 3dc1 3ad1 3ac1 3cd1
~~~

这里不增加物理轨迹、抽样、初态替换、步长近似或动力学级数截断。只收紧特定正向静态矩，没有给出有符号传播或整段相机 KL 的结论。
