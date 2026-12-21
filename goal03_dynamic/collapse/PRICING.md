# 两次传播的物理定价

承接[积分核](PROOF.md)，用 $U=Y^2+.115\|X_\perp\|^2$。对静态矩序列 $V_m=\mu U^m |f|^p$，沿用[真实半群界](../lag_cv/PROOF.md)，以帧为时间单位写
$$
 Q_n(d,V)=\sum_{m=0}^n \binom nm(hd)^{n-m}V_m\prod_{i=m}^{n-1}(30.41+4i).
$$
这是物理时距不大于 $hd$ 时，早端 $|f|^p$ 乘晚端 $U^n$ 的期望上端。对 U 的幂取界不需要改变实际物理时间。设 $z=p+\lambda,\ t-y=q+\rho$，则 $d_y=p+1$，$d_t=p-q+1_{\lambda\ge\rho}$。有中间帧时 p、q 改指 x 和 t 相对 y 的整数格差，$d_t=p-q+1$，第 r 个中间帧用 $p+1-r$。

## 梯度、力与单模

用[同一比较扩散](../stein/PROOF.md)的[单模矩](../stein_leg/PROOF.md)、[非零模矩](../stein_perp/PROOF.md)和[独立复核](../stein_perp_review/REVIEW.md)。[力矩复核](../force_review/REVIEW.md)从反向标签重建非零动量分箱，并扩展至单方向三、四次力矩。记
$$
 D_{i,m}^{(2)}=\mu U^m |D_i^-|^2,\quad F_{j,m}^{(4)}=\mu U^m |D_j|^4,\qquad X_{k,m}^{(r)}=\mu U^m |X_k|^r.
$$
对 $m\le3$ 可用[上一轮](../orbit_new/REPORT.md)的 $R_i-2T_i$ 上包，也可用 $\|D_i\|_m+2\|v_i\|_m$。对 $m=4$，用[相同的加权 Bochner 公式](../weighted_cv/PROOF.md)，把左端目标换成 $U^4$，使用 $e=1$，测试函数仍为两个三次幂。其生成元具有负四次项。[velocity.py](velocity.py) 用有理数逐个谱端、目标位及坐标锥核验，参数和覆盖记录见 [velocity.json](velocity.json)。不假设得分为高斯。

[moments.py](moments.py) 计算单个有向场模的 $r=6,8,10,12,14$ 次积分和[标记三腿](../six_j/PROOF.md)的 $\mu U^m J_i^2$（键 0）。两者都展开 $U^m\le[(\xi+u)^2+.115(V+w)^2]^m$，记 $u=|W_0|,\ w=\|W_\perp\|,\ s^2=u^2+w^2,\ T=W\cdot KW,\ \xi=|G_0|,\ V=\|G_\perp\|$。高斯 G 与位移 W 可相关。

对位移 $u^a w^b\prod S_k^{m_k}$，$S_k$ 是 W 在壳 k 上的实长度。令 $m=\sum m_k,\ n=a+b+m,\ x=n/r$，其中此处 r 为可用偶位移阶，$r\ge n$。$n=0$ 时位移因子取一。令 $H=\min(b+m,2x),\ e=\min(H,m)$。对壳长度按算术几何平均，另用 $T\ge9w^2$，先取出
$$
 9^{-(H-e)/2}\prod_{m_k>0}(m_k/m)^{m_k/2}K_k^{-em_k/(2m)}.
$$
剩余 $u^a w^{b+m-H}T^{H/2}$ 的 $1/x$ 范，对每个 $2j\le r-2,\ l=b+m-(j+1)H\ge0$ 用
$$
 (E s^{r-2-2j}w^{2j}T)^{H/2}
 (E s^r)^{x-H/2}
 \left(\frac{a}{a+l}\right)^{a/2}
 \left(\frac{l}{a+l}\right)^{l/2}.
$$
这是提取 $w^{jH}$ 后对其余零模与非零模方向取最大，再用 Hölder。零次因子取一。单模 m 条位移另乘 $2^{-m/2}(2/n_k)^{\min(x,m/2)}$，用壳的 $n_k/2$ 个共轭对平均。无其他位移时可直接取已证的单模 r 范。标记三腿按旧的同方向掩码，保留二次式的全部交叉组。

高斯括号取 $1/(1-x)$ 范。零模与纯非零高斯独立。单模处高斯复模方服从速率 $q_k$ 的指数律。乘 $|G_k|^{2b}$ 后归一化，相当于把该模方加上一个形状 b、速率 $q_k$ 的独立 Gamma 变量。故
$$
 E V^{2a}|G_k|^{2b}=\frac{b!}{q_k^b}\sum_{j=0}^a\binom aj E V^{2(a-j)}
 (2/q_k)^j b(b+1)\cdots(b+j-1).
$$
b 为零时仅留 j 零项。相邻偶指数按联合对数凸性插值。标记三腿以 Hölder 分离 V 与掩码系数，后者沿用[精确相位矩](../six_j/cubic_cost.py)。$x=1$ 只留高斯项为常数的选择。

## 传播分配

[estimate.py](estimate.py) 在早端对 $G_i$ 用 $P_{hz} Y^6\le Q_3(z,(U^m)_m)$，先合并同一标记方向再取绝对值。对 $Q_3$ 的每个 m，以
$$
 \mu U^m |D_i^-|J_i\ \text{的方向平均费用}\ \le\
 \min_{0\le n\le4,\ 0\le2m-n\le4}\sqrt{D_{i,n}^{(2)}\,\mu U^{2m-n}J_i^2}
$$
定价。准确地说，第一因子是标记槽整壳的均方根而非任意选一方向后的点态模长，积分后由对称性给单模二矩。对晚端 $C_i$ 则用[晚端同向二矩](../orbit_new/prices.json)及 $Q_\ell(d_y,D_i^{(2)})$，$\ell=2,3$。

第二核分两项。漂移项先用 Markov 性把 $Z_t$ 恢复为末端 $Y^6$，对四个时间点分配 $U^4,U^1,U^3,U^3$ 和 Hölder 指数 $2,4,8,8$，因为 $4/2+1/4+3/8+3/8=3$。得
$$
 Q_4(d_y,D_i^{(2)})^{1/2}Q_1(d_t,F_j^{(4)})^{1/4}
 Q_3(d_k,X_k^{(8)})^{1/8}Q_3(d_l,X_l^{(8)})^{1/8}.
$$
当 $k,l$ 都停于 t 时，后面三因子还可以整个换成 $Q_2(d_t,(\mu U^m |D_j X_k X_l|^2)_m)^{1/2}$，使用[同刻的方向平均](../pair_force/PROOF.md)。只要 k 停于 t，也可以换成
$$
 Q_1(d_t,(\mu U^m |D_j X_k|^3)_m)^{1/3}Q_4(d_l,X_l^{(6)})^{1/6}.
$$
因为 $4/2+1/3+4/6=3$，这次用的是[联合三矩](../pair_force/ONE.md)。k 和 l 可交换。两种改进在 [paired.py](paired.py) 代入核以后逐行应用，完整保留未改进的对照。

梯度项用[真实零模灵敏度](../grad_y/PROOF.md)。取其中 $n=0$，实际梯度时距不超过 $h d_t$，上端为
$$
 12 h d_t\, C_{j,0}(h d_y)
 Q_3(d_y,D_i^{(2)})^{1/2}
 Q_3(d_k,X_k^{(6)})^{1/6}Q_3(d_l,X_l^{(6)})^{1/6}.
$$
其中 12 来自梯度的 2 与零模幂微分的 6，另可选整项的原时距统一界。对[两种核](transport.json)都重新计费。按格定价不依赖中间整数帧与外层漂移独立，也没有把 G 的高斯轨道当成物理轨道。
