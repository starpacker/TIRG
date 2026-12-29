# 可移动定厚子壳的平均方向

本页只在可选的数学隐藏块上成立。固定原 UV 最外层没有选择自由。不同子壳用各自的补集历史，没有把原动力学分解为独立壳。以下 $O(R^{-\infty})$ 表示对任意固定正幂均可给出相应上界。沿用 gain.md 的质量窗和 separated.md 的符号。

## 1. 不要求低历史嵌套的带权选择

在 (2) 已成立的外区 $[(1-\delta_0)R,R]$ 内，取 $N\asymp R$ 个互不相交的定厚子壳 $H_i$，可全部与原 UV 边界保持正比例距离。半径仍与 $R$ 同阶，第 (3) 式在各自半径处的证明不变。令 $m_i=E[H_i\mid\mathcal L^i_t]$，$\mathcal L^i_t$ 是其余**所有**模式的真实历史。取快窗长度 $T=C_0\log^2(eR)/R^2$。原相机帧距不变。

对任一真实有界路径标记 $|Y|\le1$，$s^2=E Y^2$，有
$$
 \sum_i E[Y^2\sup_{[-T,0]}|H_i|^2]
    \le C R\log^4(eR)s^2+O(R^{-\infty}).                         \tag{22a}
$$
逐路径将 $|H_i(t)|^2$ 上包为初值平方、漂移积分平方、噪声增量最大值平方之和的三倍。第一项求和至多总径向能量 $Z$，真实径向指数尾支付 $CR s^2$ 加指数余项。漂移项求和至多
$$
 T\int_{-T}^0 |b|^2dt\le C TR^5\int_{-T}^0(1+Q_4+\|\Pi\psi^3\|^2)dt ,
 \qquad Q_4=\int\psi^4 .
$$
使用真实投影三次能量 tirg_actual_projected_cubic_rare_energy 第 (2) 式，路径权取 $Y^2$，时间核取窗指标函数。对 $s^2\ge\exp(-\log^2(eR))$，加权上界为 $C TR^5(T+R^{-2})s^2$。更小质量用 Cauchy 和固定阶多项式矩给超多项式余项。噪声方面，用所有实坐标 Brownian 增量各自最大值平方的和上包。反射界加对 $O(R^3)$ 坐标取并集，给每个最大值平方同时不超过 $C T\log^2(eR)$，例外超多项式小。求和费用至多 $C R^3 T\log^2(eR)s^2+O(R^{-\infty})$。无需标记与噪声独立。

对每个壳，$S_i=1+\sup |m_i|^2$ 满足
$$
 E[Y^2 S_i]\le C E[Y^2(1+\sup |H_i|^2)]+O(R^{-\infty}).           \tag{23}
$$
对 $x\ge C$，取 $|m_i|$ 首次触及 $x$ 的低历史停时 $\tau$（包括起点已越界）。在 $\tau$ 已触及且 gain.md 第 2 节的最优损失未超限的低可测事件上，$P(|H_i(\tau)-m_i(\tau)|>x/2\mid\mathcal L^i_\tau)\le(2C_1/x)^{p_*}$，$p_*=2\lceil R^2\rceil$。停时后验矩等式可由有限网格上取整逼近及有限盒连续矩过程推出。取 $C>4C_1$，故带权触及概率至多 $E[Y^2 1_{\sup|H_i|\ge x/2}]+Ce^{-cR^2}$。积分至 $x=R^3$，更高处用 $|m_i(t)|\le E[\sup|H_i|\mid\mathcal L^i_t]$、Doob 及真实径向最大值固定阶矩 $E\sup Z^j\le C_j R^j$。得 (23)。

因此对预先指定的有限个标记（这里取 $U,W$），有同一确定性子壳使
$$
 E[U^2 S_i]\le C p^2\log^4(eR)+O(R^{-\infty}),\qquad
 E[W^2 S_i]\le C J^2\log^4(eR)+O(R^{-\infty}).                    \tag{24}
$$
由 (22a)、(23) 得各标记的平均上界。对每个标记用 Markov 选取在实际有限平均值的 $2m$ 倍以内的指标，再对 $m$ 个标记取交集。壳的选择依赖分布与指定测试族，不依赖某次读数。

## 2. 完整平均方向的费用

固定上述一壳，略去下标。使用 separated.md 的记号。若 $B$ 是停前的 $\int k\|G\|^2$，剩余条件期望有常数上界，故 $P(B>x)\le Ce^{-cx}$。用 $|u_t|^2\le E[U^2\mid\mathcal L_t]$ 及 (24)，
$$
 E\int k|u|^2|m|^2\|G\|^2dt
 \le E[U^2 S B]+O(R^{-\infty})
 \le C p^2\log^6(eR)+O(R^{-\infty}).                            \tag{25}
$$
在 $B=\log^2(eR)$ 处切分即可，尾部用 $S$ 多项式矩。去停止的代价同前。对 $G_Q$，在 $|m|^2$ 的每个水平首次触及时，后续 $\int |G_Q|^2$ 条件期望不超过 $2E[W^2\mid\mathcal L_\tau]$，因此
$$
 E\int k |m|^2 |G_Q|^2dt\le2E[W^2 S].
$$
对混合创新 $H_K$，按 (19) 还需估计 $m$ 乘 $z\tilde G$ 和 $z G$。对正则化非负权 $w$，$z=E[w|\mathcal L_t]$，$q=Ew$，$z\le\widetilde E[w\mid\mathcal L_t]$。令 $\tilde B=\int 1_{t<\sigma} k\|\tilde G\|^2dt$。由 (18)，$\tilde B$ 在倾斜测度下有同样的指数尾，因而
$$
 E\int |m|^2 z^2 d\tilde B
 \le q\widetilde E[w S\tilde B]
 \le C\log^2(eR) E[w^2 S]+O(R^{-\infty}).
$$
尾部用 $q\widetilde E S^2\le E S^2$。未倾斜的 $G$ 项如 (25)。$d=\tilde m-m$ 在停前有常数界，去停用 separated.md 第 4 节同样估计并加入 $S$ 的固定高矩。正负拆分后得到
$$
 E\int k |m|^2\|H_K\|^2dt\le C J^2\log^6(eR)+O(R^{-\infty}).        \tag{26}
$$

完整 $h=H^T M H$ 的原增益是 $a_M+2G^TMm$，混合协方差 $\operatorname{Cov}_\pi(h,Q)$ 的创新系数则为 $H_c+2H_K^TMm+2G^TMK$。最后一项用停前 $|K|^2\le C E[W^2\mid\mathcal L_t]$ 和 $B$ 的尾得到平方积分 $CJ^2\log^2(eR)$ 加超多项式余项。由 (16)、(25)、(26) 及 Cauchy，
$$
 \boxed{
 E\int k\big[|u|\,|a_M+2G^TMm|\,|G_Q|
     +|G_U|\,|H_c+2H_K^TMm+2G^TMK|\big]dt
 \le CpJ\log^3(eR)+O(R^{-\infty}).}                               \tag{27}
$$
这是工程坐标下的**完整二次**创新费，物理量除 $R$。若保留较长积分窗，先处理快窗，更早部分因 $k$ 超多项式小，只用径向多项式矩和鞅能量即可。固定最外圈 $2G^TMm$ 仍不能由此结论定价。不同壳的补集历史不嵌套，证明仅对每个壳作一次停止和投影，不交换不同壳的条件期望，也没有证明低历史条件均值在含噪五帧之间的变化。
