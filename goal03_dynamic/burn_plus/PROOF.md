# 单变量三线性不等式的最佳常数与三维耗散

**定理。** 对所有次数至多为 3 的实三角多项式 $H,D$，在 $d\theta/(2\pi)$ 下
$$
 2\int DD'H'\le \int H^2D^2+C_*\int(D')^2,
 \qquad C_*=\frac{54+24\sqrt6}{5}. \tag{1}
$$
这是最佳常数。导数均为角导数。通过 $H$ 的任意实数倍缩放并优化，(1) 等价于
$$
 \left(\int DD'H'\right)^2
 \le C_* \int H^2D^2\int(D')^2 .
$$

**必要性。** 令 $x=(3+2\sqrt6)/10,\ m=\sqrt{x}$，取
$$
 D=m+\cos(3\theta),\qquad H=A+\frac{C_*}{m}\cos(3\theta),\qquad A=-\frac{C_*}{x+1/2}.
$$
此时 $\int(D')^2=9/2$，$\int DD'H'=9C_*/2$。由 $\int\cos^4(3\theta)=3/8$，
$$
 \int H^2D^2=A^2(x+1/2)+2AC_*+\frac{C_*^2}{x}(x/2+3/8)=9C_*/2.
$$
故 (1) 取等号，任何 $C<C_*$ 均不成立。该候选也可从两谐波子空间导出。固定 $m$ 后在 $H=A+B\cos(3\theta)$ 中优化得到的商为 $36x(2x+1)/(8x^2-6x+3)$，其正驻点满足 $20x^2-12x-3=0$，恰给上述 $x$。

**充分性。** 写 $H=\sum h_i e^{\mathrm i i\theta}, D=\sum d_i e^{\mathrm i i\theta}$，所有输入频率均在 $[-3,3]$ 内，负频为共轭。对 $0\le k\le6$ 先取按 $i$ 升序排列的列向量
$z_k=(h_i d_{k-i}:k-3\le i\le3)$。在 $k=1,2,3$ 三个向量末尾分别增添一个分量 $d_k$。没有 $d_0$ 列。置 $z_{-k}=\overline{z_k}$。设 $G_k$ 是 [gram.json](gram.json) 对应的七个实对称矩阵，各元素 $[a,b]$ 代表 $a+b\sqrt6$，其中 $a,b$ 都是有理数。精确恒等式为
$$
 \int H^2D^2-2\int DD'H'+C_*\int (D')^2
 =\sum_{k=-6}^{6}z_k^*G_{|k|}z_k . \tag{2}
$$

以下给出检验细节，所有计算均在 $\mathbb Q(\sqrt6)$ 中。由频率守恒，左侧依次展开为
$$
 \sum_{i+j+u+v=0}h_i d_j h_u d_v
 +2\sum_{i+j+v=0}ij h_i d_j d_v
 +C_*\sum_i i^2d_i d_{-i}.
$$
二次的四个、三次的二十个和四次的七十二个无序系数均与右侧相同。三次部分也等于 $-\sum_{i+j+v=0}i^2h_i d_j d_v$，但核验使用直接导数，避免合并 $j=0$ 时的重数错误。对各个矩阵递归取正主元做精确 Schur 补，最终余块均全零。对角项的符号由比较有理平方 $a^2$ 与 $6b^2$ 得出。所得非负频块秩依次为
$$
 (6,7,6,4,3,2,0).
$$
故 (2) 给出 (1)。见 [verify.py](verify.py)、[field6.py](field6.py) 及 [回执](verify.json)。

另有完全独立的 [real_audit.py](real_audit.py) 和 [回执](real_audit.json)。将实基底 $1,2\cos\theta,2\sin\theta,\ldots,2\sin3\theta$ 及导数展开为 $\cos\theta,\sin\theta$ 的幂，按[纯幂积分公式](../burn/BERNSTEIN.md)精确求左侧。对右侧仅保留非负块，正频贡献加倍取实。所有 $28^2+7\cdot28+28=1008$ 个实单项式的两种系数均一致。另清分母，由行列式的排列定义，用整数对计算全部 359 个主子式，均非负。此程序独立于第一套的数域、系数归类和 Schur 代码。

[proposal.py](proposal.py) 只用于说明如何得到表格。保持各单项式总系数不变，以对数行列式障碍寻找近似半正定块，再将 $k=0,3,6$ 在上述等号场上的向量设为核向量。相应约束可取系数为
$$
 (1,0,0,-4x/(x+1/2),0,0,1),\qquad
 (A,0,0,C_*,1),\qquad (1).
$$
用数域上的线性消元重设主元变量，余下变量取近似表的有理舍入。近似求解不参与 (2) 的证明。

## 三维原驱动的应用

沿用[原盒投影及梯度定义](../burn/BERNSTEIN.md)。固定其余两坐标，任一轴上的角频至多为 3，逐轴缩放 $H$ 并取 Cauchy，可得
$$
 \left|\langle D\nabla H,\nabla D\rangle\right|
 \le \sqrt{27 C_*}\|HD\|\,\|\nabla D\| .
$$
这里 $27=3^2\cdot3$，前者为物理梯度尺度，后者来自三轴求和。完整乘积在空间积分前不截断，投影只因 $D=\Pi D$ 在最后移去。原漂移有
$$
 \langle D,DB(H)D\rangle
 \le-\|D\|^2-\big(1-54g^2 C_*\big)\|\nabla D\|^2
 \le-\|D\|^2-\frac{2396-324\sqrt6}{3125}\|\nabla D\|^2
$$
对全部 $|g|\le.02$ 成立。因而 [同步差估计](../burn/BERNSTEIN.md) 也可保留 $>.51275$ 的非零模梯度耗散系数。单变量常数的最优性不意味着三轴合并也最优。此结果只针对原固定三维盒的连续生成元。

在仓库根目录复算

```powershell
python -B -X utf8 goal03_dynamic/burn_plus/verify.py
python -B -X utf8 goal03_dynamic/burn_plus/real_audit.py
```
