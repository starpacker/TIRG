# 六个零模腿的同刻项与场能量联合限制

原三维有限盒连续稳态取 $Y=X_0-.824$，$a=(1,0,0), c=(1,2,0), d=(-1,-1,0)$。同刻静态项满足
$$
 |M(0)|=\left|E_\mu Y^6 X_a X_c X_d^2\right|
 \le .00638989455593877367127 .
$$
沿用 [原有向轨道](../six_static/PROOF.md) 的全部 83 个非零位移项。采用 [同一 Stein 耦合的新半径](../burn_stein/PROOF.md)，没有将原先其他耦合的矩拼入。本界低于 [上一同刻界](../six_static2/PROOF.md) 的 44%。按 [原核](../six/kernel.json) 静态系数，未再加任何控制项时，静态部分绝对上端为 $1.070908\times10^{-6}$。当核被重新分配时应使用 $|M(0)|$ 乘更新后的系数。这只是同刻项，不决定全体传播余项的符号。

## 1　解析方向分配

令 $W=X-Z,\ s=\|W\|,\ w=\|W_\perp\|,\ T=\langle W,KW\rangle$。对 $\ell=1,2,3$ 以 $L_\ell$ 表示 W 在对应壳 $k_\ell=9,18,45$ 上的实长度。对偶数阶 p 记
$$
 S_p=E s^p,\quad
 Q_{p,k,\ell}=k_\ell E[s^{p-2k}w^{2k-2}L_\ell^2],\quad
 J_{p,k}=E[s^{p-2k}w^{2k-2}T].
$$
有 $S_p\le R_p,\ \sum_\ell Q_{p,k,\ell}\le J_{p,k}\le P_{p,k}$，其中 $R_p,P_{p,k}$ 分别取 [transfer.json](../burn_stein/transfer.json) 的 s 栏 p 次幂和 steps[k].gradient。对非偶阶 $r\in[p,p+2]$，令 $\lambda_p=(p+2-r)/2,\ \lambda_{p+2}=1-\lambda_p$，对 S 和 Q 用 Hölder，即 $S_r\le\prod_e S_e^{\lambda_e},\ Q_{r,k,\ell}\le\prod_e Q_{e,k,\ell}^{\lambda_e}$，零权重端点忽略。

仍由 [原相位和精确高斯矩公式](../six_static/PROOF.md)，纯高斯项在十二条有向边取实平均后均值为零。固定一项，取 $i$ 条零模位移、$u_\ell$ 条第 $\ell$ 壳位移，$j=\sum u_\ell,\ n=i+j>0$。任取 $r\ge n$，$\alpha=n/r$。仅在全部十腿为位移时用 $\alpha=1$。高斯系数
$$
 C=\binom6i\binom2{u_2}
 \,\|G_0^{6-i}\|_{1/(1-\alpha)}\,\|C_u\|_{1/(1-\alpha)}
$$
使用原程序 gn 的上端；$G_0=Z_0-.824$，它与其余高斯独立。位移可依赖全部高斯变量。需要支付的另一因子是 $\||W_0|^i\prod L_\ell^{u_\ell}\|_{1/\alpha}$。

$j=0$ 时直接用 $S_r^\alpha$。否则取 $h=\min(j,2\alpha)$，整数 $1\le k\le\min(r/2,j/h)$，$f=j-kh$。可得
$$
 \||W_0|^i\textstyle\prod L_\ell^{u_\ell}\|_{1/\alpha}
 \le
 A\, S_r^{\alpha-h/2}\prod_\ell Q_{r,k,\ell}^{h u_\ell/(2j)},
$$
$$
 A=\left(\frac i{i+f}\right)^{i/2}
   \left(\frac f{i+f}\right)^{f/2}
 \prod_\ell
 \left(\frac{u_\ell}{j}\right)^{(1-h/j)u_\ell/2}
 k_\ell^{-h u_\ell/(2j)} .
$$
零次幂均为 1，$i+f=0$ 省去前两项。证明时先保留各 $L_\ell$ 的 $h u_\ell/j$ 次幂，剩余用 $\sum L_\ell^2\le w^2$ 和加权算术几何平均支付。将 $w^{(k-1)h}$ 随保留的 $L_\ell$ 一起分配到 Q 中。剩下 $|W_0|^i w^f$ 再由 $|W_0|^2+w^2=s^2$ 支付，恰得 A。此时各乘积因子总权为 $\alpha$，故应用 Hölder 即证。

将各个 $S_p,Q_{p,k,\ell}$ 分别除以 $R_p,P_{p,k}$ 记作非负变量 $x_{p,0},x_{p,k,\ell}$。每项化成 $C' \prod x_t^{\beta_t}$，$\sum\beta_t=\alpha$。对任意预选正锚点 $\bar x$，加权算术几何平均给
$$
 C'\prod x_t^{\beta_t}\le C'\prod\bar x_t^{\beta_t}
 \left(1-\alpha+\sum_t\beta_t x_t/\bar x_t\right).
$$
锚点无需可行。程序比较若干有理 $(r,k)$ 的锚点价格后，固定一对并采用对应的完整仿射上端。每个不等式对原耦合独立成立；该选择只影响上界质量，不要求找到最优参数。程序中的锚点是辅助常数，验算只用有理数与逐项向上舍入。

## 2　场幅与梯度不能同时达到单独上端

写 $J=J_{p,1}, S=S_p$。沿用 [burn_stein 式 (2)](../burn_stein/PROOF.md)，取 $h=2/p,\ \zeta=1-h,\ \theta=1-1/p$，常力上端 $r_0=.00141911$，耗散系数 $\gamma=.66871$，
$$
 S+\gamma J+S^{1+h}/24
 \le a S^\zeta+b(S+tJ)^\zeta+r_0 S^\theta.
$$
此处 $a,b$ 是同一噪声矩阵的两条上端，由 transfer.constants 按所选 t 重算。任取 $x>0,z>0$，在 $(S,J)=(x^p,zx^p)$ 用凸项下切线、凹项上切线，记 $F=(1+tz)^\zeta$，则 $A S+B J\le L$，其中
$$
 \begin{aligned}
 A&=1+(1+h)x^2/24-\zeta[a+bF/(1+tz)]/x^2-\theta r_0/x,\\
 B&=\gamma-\zeta bt F/[x^2(1+tz)],\\
 L&=h x^{p-2}(a+bF)+r_0 x^{p-1}/p+h x^{p+2}/24.
 \end{aligned}
$$
F 向上舍入使左侧更小且右侧更大。对用到的 p 均验得 $A,B,L>0$。因此
$$
 u x_{p,0}+v\sum_\ell x_{p,1,\ell}\le1,\qquad u=AR_p/L,\quad v=BP_{p,1}/L .
$$
设上一节合并后的场斜率 c、三个 $k=1$ 的最大方向斜率 d。旧独立预算为 $c+d$，新预算可减去
$\min(c/u,d/v)\max(0,u+v-1)$，因为两类变量各自最多为 1。其余梯度组分别取该组最大方向斜率即可。只出现 $p=4,6,8,10$，额外梯度组为 $p=6,k=3$。在原有限展开上逐项求和，不需要方向区域的数值细分。

| 项 | 仿射价格上端 |
|---|---:|
| 全部截距 | .003077234 |
| 4 阶 | .001648149 |
| 6 阶 | .001532109 |
| 8 阶 | .000130549 |
| 10 阶 | .000001856 |

表内单独上舍入，整体上端用 [stationary.json](stationary.json) 中未缩短精度。运行 `python -B -X utf8 goal03_dynamic/strong_static/stationary.py`。脚本调用上游六零模程序仅为高斯系数和轨道计数，其旧位移预算不参与本证书。无新增抽样、确认集读取、初态替换和物理时间离散。
