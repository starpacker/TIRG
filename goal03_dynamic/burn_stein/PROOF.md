# 利用球截断分配方向耗散

对原三维有限盒的连续漂移，任意场和任意切向量满足
$$
 \langle D,DB(H)D\rangle\le-\|D\|^2-.66871\|\nabla D\|^2. \tag{1}
$$
该点态不等式用于同一稳态 Stein 耦合后，在固定原反向漂移价格及原核变差的对照中，双漂移绝对上端由 $42.26582$ 降至 $31.33862$，梯度上端由 $.446961$ 降至 $.310482$，单位 $10^{-6}$。这里只计算 [pair_orbit](../pair_orbit/PROOF.md) 的两类支出。总传播余项符号及相机 KL 仍需另外论证。

## 1　面上对角方向的四阶三角多项式

在单变量归一角积分下，对任意次数不超过 4 的实三角多项式 $h,d$ 有
$$
 2\int dd'h'\le \sum_{k=-8}^8 w_{|k|}|(hd)_k|^2+C\int (d')^2,\qquad C=30.675,
$$
$$
 (w_0,\ldots,w_8)=10^{-4}(6138,6057,6234,7068,8351,9586,10373,15686,20454).
$$
与 [三阶单变量证书](../burn_plus/PROOF.md) 一样，置 $z_k=(h_i d_{k-i}:k-4\le i\le4)$，$0\le k\le8$，仅为 $k=1,2,3,4$ 额外附加 $d_k$。右端减左端是
$\sum_{k=0}^8(2-1_{k=0})z_k^*G_k z_k$，$G_k$ 为 [gram.json](gram.json) 的实对称有理块。复指标多项式验证 [diagonal.py](diagonal.py) 用 $w_{|i+j|}$ 给 $h_i d_j h_r d_v$ 计入原系数，另用 $2ij$ 给三次项 $h_i d_j d_v$ 计入原系数，均要求总频率零。183 组系数残差为零，49 个有理 Schur 主元全正。[audit.py](audit.py) 从实三角基底出发，将每个乘积分解到 0 至 8 次谐波后加权，逐一比较 2475 个实多项式系数，并用清分母的 Bareiss 消元核对全部顺序主子式为正。[proposal.py](proposal.py) 仅产生候选。

取 $\mathcal V=\{v\in\mathbb Z^3:|v|^2=2\}$ 的十二个有符号方向，记均匀平均为 $E_v$。直接枚举有
$$
 E_v vv^\top=2I/3,\quad
 \max_{|i|\le3,v\in\mathcal V}|v\cdot i|=4,\quad
 \max_{|k|\le6}E_v w_{|v\cdot k|}=19999/20000 .
$$
因此对 $h(s)=H(\theta+sv),\, d(s)=D(\theta+sv)$ 可以套用单变量不等式。对 $\theta$ 积分时，同一轴向频率上的不同三维 Fourier 系数由正交性解耦，故第一项变为 $\sum_k w_{|v\cdot k|}|(HD)_k|^2$。完整乘积支撑在半径 6 球内。对 v 平均，记 $T=\|\nabla D\|^2,\ B=\langle D\nabla D,\nabla H\rangle$，物理梯度为三倍角梯度。由上式
$$
 \tfrac4{27}B\le\|HD\|^2+\tfrac{2C}{27}T .
$$
对 H 的所有实数倍优化，$B^2\le(27C/2)\|HD\|^2T$。在原变分漂移中加上 $-\|HD\|^2/2$，配方后的 T 损失为 $27Cg^2\le .33129$，得到 (1)。这里运用了三维球的有限支撑，没有声称 (1) 为最优。

## 2　同一弱耦合的径向与梯度矩

记 $W=X-Z$，比较端 $Z=.824 e_0+G$，沿用 [Stein](../stein/PROOF.md) 的同一共同耦合、常漂移余项 $r=.00141911$、噪声差矩阵 $N$。置 $s=\|W\|,\ w=\|W_\perp\|,\ T=\langle W,KW\rangle$，$\alpha=.66871$。以 $H=(X+Z)/2$ 极化 (1) 有
$$
 -\langle W,B(X)-B(Z)\rangle\ge s^2+\alpha T+s^4/24 .
$$
取偶数 $2\le p\le14$，$S=Es^p,\ J=Es^{p-2}T,\ \zeta=1-2/p,\ \theta=1-1/p$，则 $0\le J\le81S$。对任意 $t\ge0$，置
$$
 a\ge\|\|N\|_{\rm HS}\|_p^2,\qquad
 b\ge (p-2)\|\|N(I+tK)^{-\zeta/2}\|_{\rm op}\|_p^2 .
$$
采用 [u_project](../u_project/PROOF.md) 的 noise 函数，传入 $\delta=1$，将 $a,b$ 两项分开保存。对 $s^p/p$ 应用弱生成元，轨迹余项只用多项式可积性。由谱幂凹性
$\|(I+tK)^{\zeta/2}W\|^2\le s^2(1+tT/s^2)^\zeta$，HS 项与算子项分别作 Hölder，得
$$
 S+\alpha J+S^{1+2/p}/24
 \le a S^\zeta+b(S+tJ)^\zeta+r S^\theta . \tag{2}
$$
$p=2$ 时算子项省略。若 $S=0$ 则位移矩全为零。

**场矩。** 令 $y=S^{1/p},\,z=J/S$。由 $(1+tz)^\zeta\le1+\zeta tz$，若
$$
 x^2+x^4/24\ge r x+a+b,\quad \alpha x^2\ge\zeta bt,\quad x>0 ,
$$
则 $y\le x$。否则对 $y>x$ 两式左侧相对右侧严格增长，与 (2) 矛盾。与 [u_project](../u_project/checked.json) 已有上包取小。

**梯度矩。** 非零 J 时令 $y=J^{1/p},\,z=S/J\ge1/81$。舍弃四次耗散后 (2) 给
$$
 y^2(z+\alpha)\le a z^\zeta+b(z+t)^\zeta+r y z^\theta.
$$
欲证 $y\le x$，只需将右端 $y$ 换为 x，再将三个幂函数分别用同一正点 $z_*$ 处的上切线替换，其和在 $z=1/81$ 的值与斜率均不超过左侧 $x^2(z+\alpha)$。由于各项非负，若 $y>x$，则左侧乘 $(y/x)^2$ 后增长更快。程序用浮点选择 $z_*$，最后对每个切线斜率、截距和端点用有理算术和上侧整数根核验。两类 t 可独立选择，因为它们是对同一生成元恒等式的不同定价。

**混合矩。** 记 $A_j=E s^{p-2j}w^{2j}$，
$B_{j-1}=E s^{p-2j}w^{2j-2}T$。由 $A_1\le J/9$ 开始，沿用 [stein_perp](../stein_perp/PROOF.md) 的式 (3) 与 [梯度切线核验](../stein_perp/weighted.py)。唯一更换的径向行是
$(a_{\rm rad},b_{\rm rad},C_{\rm rad})=(1,9\alpha,\mathrm{noise}(p))$，即径向耗散无超额尾项。此处 noise 来自 [coupled.py](../stein_perp/coupled.py)，不含 t 插值。非零模那一行仍用原来对 $\|Z\|^2$ 的熵估计。每步都可与同一耦合旧上包取小并使用 $A_j\le B_{j-1}/9$。回执 steps[j] 的 moment、gradient 分别是 $A_j,B_{j-1}$ 的上端。

| p | $\|s\|_p$ | $J^{1/p}$ | $\|w\|_p$ |
|---|---:|---:|---:|
| 2 | .154485 | .196219 | .065407 |
| 4 | .248938 | .211999 | .114565 |
| 6 | .363457 | .299460 | .180648 |
| 8 | .486691 | .401108 | .250339 |
| 10 | .612374 | .511951 | .325948 |
| 12 | .739162 | .628835 | .407329 |
| 14 | .866494 | .750157 | .503561 |

## 3　六零模历史项的输入

[burn_prices.py](burn_prices.py) 的 install() 在独立 Python 进程装入 [collapse](../collapse/PRICING.md) 所用的同一耦合上端。对第 p 阶，norms[p] 是 $S$，P[p][j-1] 是 $B_{j-1}$ 的价格。另在一条有向复模上按该壳实维 $n_k$ 用
$$
 E|W_i|^p\le\frac{\min(A_{p/2}, B_{p/2-1}/k)}{n_k\,2^{p/2-1}},
$$
这是对 $n_k/2$ 个实平面长度的 p 次幂和应用球壳对称性。程序保留同一耦合的 [单模旧估计](../stein_leg/PROOF.md)，不拼接旧的其他最优耦合。

用 [score_apply](../score_apply/static.py) 的径向及带权各模程序复算 moments、radial。pairs(D,M) 接受 Dminus2 字典和 moments 字典，按 [pair_orbit](../pair_orbit/PROOF.md) 的 344 行逐一返回 drift、gradient 的单位变差上端，二者可分别与其他有效单位上端取小。独立回执 [burn_prices.json](burn_prices.json) 使用 [score_direct](../score_direct/verified.json) 的 D 作对照，保留原 [collapse/account](../collapse/account.json) 中的核变差。改进双漂移 299 行和梯度 344 行。未在这里重做总核权优化。

仓库根目录逐条复算，每条在新进程执行，核对同名 JSON。

```powershell
python -B -X utf8 goal03_dynamic/burn_stein/diagonal.py
python -B -X utf8 goal03_dynamic/burn_stein/audit.py
python -B -X utf8 goal03_dynamic/burn_stein/transfer.py
python -B -X utf8 goal03_dynamic/burn_stein/burn_prices.py
```

没有增加抽样、访问确认集或引入物理时间步。稳态连续传播的历史项定价不自动适用于原制备和离散电影。
