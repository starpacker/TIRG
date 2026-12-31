# 真实临界灵敏度至少需要多少空间选择性

原 M1，$a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$，零外场，原球截断。沿用 [非可逆修正量公式 (3)](FEEDBACK_ZH.md)。空间积分用归一化，$s=.065,\ G=I-sK,\ c=37/300$。

**结论。** 把真实梯度 $u_t=\partial P_t q$ 在同一时刻、同一微观状态下的空间平方归一化成 $p=|u_t|^2/\|u_t\|^2$（零向量时取 1）。设 $\chi_q=V{\rm Var}_\mu q\to\infty$ 且 $E_\mu\|\partial q\|^2=O(1)$。各行独立使用下文给出的正权 $w$，$C^{-1}\le w\le C$，C 一致于体积、质量。以
$\pi\propto w(X)\|u_t(X)\|^2\,dt\,\mu(dX)$ 归一化。取全时间或截到任意捕获至少一半总能量的时刻。

| 必须出现的空间偏聚 | 全闭区间下极限 | 固定 $\beta=.234$ 下极限 |
|---|---:|---:|
| $E_\pi\,{\rm TV}(p,1)$ | $\ge .35/9$ | $\ge .42/9$ |
| $E_\pi\int(\sqrt p-1)^2$ | $\ge .0072$ | $\ge .236/24$ |
| $E_\pi(1-\sup_k|\langle e_k,u_t\rangle|^2/\|u_t\|^2)$ | $\ge .0036$ | $\ge .236/48$ |

$e_k$ 为单位复指数，第三行用第二行的权。**允许每个状态、每个时刻选择最有利的 k**。亦可换成任意模长恒为 1 的复函数。去权后保持严格正比例，但具体数字要乘 $\inf w/\sup w$。这个结论和 [低频集中二择](LEAKAGE_ZH.md) 互补，这里对空间频率分布不作假设。

## 1. 两个有界的真实占据平均

对实数 $x$ 令
$$
 Y_9(x)=\min(x^2,9),\quad
 Y_\lambda(x)=\lambda+2-\lambda^2/(x^2+\lambda-2),\quad\lambda=16,24.
$$
写 $Y(X)=\int Y_\lambda(X(y))dy$。对充分大的 R 和 H，在每个完整初态上均有
$$
 \bar Y_H=H^{-1}\int_0^H P_tY\,dt>\beta/c+\sigma_\lambda . \tag{1}
$$

对 $\lambda=9$ 取 $\sigma_9=.35$。对 $\beta\le.225$ 取 $\lambda=16$，更深处取 24，令 $\sigma_\lambda=.0072\lambda$。在 $\beta=.234$ 分别加强为 .42 和 .236。所有不等式均有严格的统一余量。

证明沿用 [单点 Fisher 证书](BIAS_ZH.md) 的任意初态时间平均极限、符号和 (1)–(6)。若有违反 (1) 的序列，取极限 $y=\langle Y_\lambda(X)\rangle$。在单点测试势内加入 $rY_\lambda(x),\ r>0$，得
$$
 E_* \le B+(p_1+18\beta p_3)m+p_2 z+p_4 Q+18a p_3 G_{\rm sp}+r y .
$$
这里 $G_{\rm sp}$ 是平均平方空间梯度。按 [均方场证书](ENERGY_ZH.md) 第 1 节定义 $v,e,\gamma$，用 $0\le m\le\sqrt z\le3/4+z/3$。记
$$
 h=(p_1+18\beta p_3+18a\gamma g_0)_+,\qquad
 b_0=v_0+18\gamma n+(v_3-162\gamma)e_0+3h/4,\qquad
 b_1=v_1+18\gamma\beta+(v_3-162\gamma)e_1+h/3.
$$
以同一组 virial 与壳约束消去 $Q,G_{\rm sp}$ 后，
$$
 y-\beta/c\ge [E_*-b_0-(b_1)_+^2/(4\gamma C_0)]/r-\beta/c,\qquad C_0=a^2/8.
$$
右边关于 $\beta$ 凹，故在各段只需核对两端。外包和合法性检查与均方场证书相同，取选权参考 $Q_*=14$。

[check_angles.py](check_angles.py) 给出每个质量区间的五个有理系数、$E_*$ 与逐格整数核验。$[-8,8]$ 内步长 $1/4096$，$Y_9$ 的折点恰是网格点，逐格二阶导数绝对值至多 2。其余两项至多 $2\lambda^2/(\lambda-2)^2<4$，所以旧的二阶上包加 $4r$ 即可。外部三个附加项均非负。逐段结果如下，数字为右端下界向下截断。

| β 段 | $\lambda=9$ | $\lambda=16$（末行 24） |
|---|---:|---:|
| 0–.07 | .862178 | .719391 |
| .07–.16 | .386296 | .238346 |
| .16–.20 | .414446 | .164362 |
| .20–.225 | .398387 | .118923 |
| .225–.234 | .350741 | .176024 |

固定 .234 的两项另在脚本核对。严格矛盾即证 (1)。有界 Lipschitz 函数 $Y_9$ 可先作一致光滑逼近，再以同一 Lipschitz 界和严格余量取极限。

## 2. 代入真实向量生成元

在 $\lambda=9$ 记 $A_\lambda(p)={\rm TV}(p,1)=\int(1-p)_+$。其余记 $A_\lambda(p)=\int(\sqrt p-1)^2$。逐状态有
$$
 \int X^2p\ge Y-\lambda A_\lambda(p).
$$
第一项来自将 $X^2$ 截到 9。其余由
$x^2p+\lambda(\sqrt p-1)^2-2(p-1)\ge Y_\lambda(x)$ 对 $\sqrt p$ 配方得到，空间平均时 $2(p-1)$ 消失。

对每个 Y，取 $\chi_c=cH^{-1}\int_0^H(H-t)P_tY\,dt$，$w=e^{2\chi_c}$。由 $Y\ge-.29$、全局有界及 Lipschitz，$2D\|\partial\chi_c\|^2$ 可由 (1) 的严格余量吸收。用 [真实向量公式 (3)](FEEDBACK_ZH.md)，在丢掉非负平方后，被积项至少为
$$
 w\left[c\sigma_\lambda\|u\|_G^2-c\lambda A_\lambda(p)\|u\|^2
 +\left(csY+(9-6a^2/s)(1-s)\right)\|\nabla u\|^2\right].
$$
空间系数大于 $cs\sigma_\lambda$，故可把首项的 G 范数换回普通范数。积分得到
$$
 c\int_0^T E_\mu w(\sigma_\lambda-\lambda A_\lambda(p))\|u_t\|^2dt
 \le\tfrac12 E_\mu w\|\partial q\|_G^2 .
$$
由 $\int_0^\infty E_\mu\|u_t\|^2dt=\chi_q/2$ 得表中前两行。又 $|\langle e_k,u\rangle|/\|u\|\le\int\sqrt p\le1$，而
$1-(\int\sqrt p)^2\ge1-\int\sqrt p=A_{16}(p)/2$，得到末行。

**适用边界。** 这些是完整临界演化的必要条件。由于权重常数尚大，数值比例只对指定能量测度报告。没有获得真实偏聚的上界，不能据此排除非零中心临界点。
