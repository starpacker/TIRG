# 有限长度径向传播与条件积分

续 [PROOF.md](PROOF.md)。本节保留 $\langle A_0 X_i,b_i\rangle$ 中的共同场，动力学始终使用完整四次作用量。

## 4　按剩余片长缩短的向量

$A_\ell=A_0 D^{2\ell}$，$W(X)=C(X)-aX$。在第 $i$ 步提议前取长度 $16-i$ 的向量 $v_i^\ell=\langle A_\ell X_i,b_i\rangle$，$\ell=0,\ldots,15-i$。拒绝后只去掉末项。接受后取首项 $v_i^0$ 作输出，余项向前移一位，并加上长度 $t=15-i$ 的增量

$$
 \eta_i^\ell + f_i^\ell,\qquad
 \eta_i^\ell=\sigma\langle\xi_i,A_\ell D b_i\rangle,\qquad
 f_i^\ell=\langle A_\ell(DX_i+\sigma\xi_i),u_i\rangle
     -h\langle A_\ell W(X_i),D b_i+u_i\rangle.                 \tag{2}
$$

这是 $X_{i+1}=DX_i-hW(X_i)+\sigma\xi_i$ 的恒等展开。不给实场定义额外扰动。若只移动向量且令增量为零，此操作使累计输出与当前向量的联合二范不增。实际输出恰为 $I_i R_i$。所以前缀 $i$ 的联合平方范数是

$$
 \sum_{j<i}E[(1-r_j)R_j^2]+E\|v_i\|^2 .
$$

令 $p=1-r_i$，$m_i=E[I_i\eta_i\mid\mathcal F_i]/p$。$p>0$，对任一零方差分量取零。由于每个标量分量给定过去为对称高斯，将门截在贡献同号的半轴后作 Cauchy，得到

$$
 E[p\|m_i\|^2]\le\tfrac12 E\|\eta_i\|^2 .
$$

确切地，$\max(E[I_i Z],0)\le E[I_i Z_+]\le\sqrt{p E Z_+^2}$。负侧同理。把所有历史和增量固定作线性拆分后，考虑只由 $I_i(\eta_i-m_i)$ 驱动的那一个向量。它与前一向量移位后的交叉项条件为零，因给定过去，乘上 $I_i$ 时取的总是同一个接受移位。平方求和得这部分的联合范数至多
$\sqrt{\sum_j(n_j^2-e_j^2)}$，其中 $n_j^2\ge E\|\eta_j\|^2,\ e_j^2=E[(1-r_j)\|m_j\|^2]$。此前的拒绝原子不变。由 $I_i m_i$ 驱动的剩余向量联合范数至多 $\sum e_j$。在 $0\le e_j\le n_j/\sqrt2$ 上二者之和各坐标单调不降，因 $\sum(n_j^2-e_j^2)\ge\sum e_j^2$。于是

$$
 G_i=\|v_0\|_2+\frac{\sqrt{\sum_{j<i}n_j^2}+\sum_{j<i}n_j}{\sqrt2}
                 +\sum_{j<i}\|f_j\|_2,\qquad
 \sum_{j<i}E[(1-r_j)R_j^2]+E\|v_i\|^2\le G_i^2.                 \tag{3}
$$

$f_j$ 按不乘旗标的高斯积分上包。对固定实际历史，拆开的序列可引用全历史的 $b_j$，无需另行运行任何物理链。若直接把 $\eta_i$ 视为接受后仍中心化，(3) 的第一项噪声预算会过低。

程序用 $G_{16}^2$ 给接受累计费，$G_i$ 给逐个 $R_i$ 的 RMS，$\sum_{i<16}G_i^2$ 给不乘接受概率的累计费。$t=0$ 时没有新向量，故 $G_{16}=G_{15}$。给定 $i$，令
$h_i(k)=A_0(k)^2\sum_{\ell=0}^{t-1}d_k^{4\ell}$。
式 (1) 取谱权 $h_i D^2$ 给
$n_i=\sigma\|\|D b_i\|_{h_i}\|_2$。
零模项用 $h_i(0)\le t A_0(0)^2$，$A_0(0)$ 表示零频乘数。类似地求 $\|\|D b_i\|_{h_i}\|_4$ 与 $\|\|u_i\|_{h_i}\|_4$。于是 (2) 的最后一项收取

$$
 h\|\|W(X_i)\|\|_4\,
   (\|\|D b_i\|_{h_i}\|_4+\|\|u_i\|_{h_i}\|_4) .               \tag{4}
$$

这里的 $h_i$ 为径向价格，与物理步长 $h$ 区分。

## 5　高斯噪声与当前场的三次相消

$\langle A_\ell D X_i,u_i^\perp\rangle$ 的单个分量绝对值不超过
$h|\kappa_i|\,|T_\ell(X_i)|$，其中
$T_\ell=\langle A_\ell D X,H(f^*)^\perp\rangle$。
保留投影后再展开所有三角。因梯度杀掉输入零模且输出去掉零模，三条腿皆非零且和为零，没有内部收缩。[cubic.py](cubic.py) 用全部非零频率 $i,j,k$，同时给 A 和 B 计价。对 $i+j+k=0$ 记

$$
 t_{ijk}=\frac{.02\sqrt{p_i p_j p_k}}3
  (c_{ij}m_k+c_{ik}m_j+c_{jk}m_i),\quad
 m_j=1_{j\in H} A_0(j)d_j^{2\ell+1}.
$$

其他位置为零。$\|\cdot\|_{4,\pi}$ 价格见下一节。该组的总 RMS 至多 $h\sqrt{\|K_i\|_2\sum_{\ell<t}\|T_\ell\|_{4,\pi}^2}$。勿用各个 Fourier 乘积的绝对值替代这组配对后又套用原三次矩。

对 $\langle A_\ell\sigma\xi_i,u_i^\perp\rangle$，给定过去，对任意单位向量 $e$，将 $\kappa_i$ 的积分平方用 Jensen 上包。在某个固定积分参数 $s$，高斯的二阶生成函数表明，$E[(e\cdot\xi_i)^2\kappa_i^2\mid\mathcal F_i]$ 相比 $K_i$ 的附加量至多
$2e^{\gamma_s}(e\cdot\theta_s)^2(E_i^2+O_i^2)\le .0351(E_i^2+O_i^2)$。一次奇偶交叉项积分为零。故这一组总 RMS 由

$$
 \sigma^2\sqrt{m_{h_i}E Z_i+s_{h_i}\|Z_i\|_2},\qquad
 Z_i=K_i+.0351(E_i^2+O_i^2)
$$

上包。$Z_i$ 在本段只代表非负函数。两组中 $u_i$ 的零模分别另付
$\sqrt t |A_0(0)|\,\|\|u_i\|\|_4$ 乘 $\|X_{i,0}\|_4$ 和 $\sigma\sqrt[4]3$。$u_i$ 和 $\xi_i$ 的相关性已经用四阶 Hölder 处理。

## 6　三次混沌与 Wick 漂移

在 $G=N(0,(Q+.6)^{-1})$ 下，$\mathcal I_3(t)$ 为三阶标准高斯混沌，张量对称，采用二矩 $6\|t\|^2$ 归一。若各项都在一个固定总动量，则 $r_i=\sum_{jk}|t_{ijk}|^2$ 是以第一腿作行的矩阵乘其伴随后的对角元，非对角全为零。此时

$$
 E_G|\mathcal I_3(t)|^4\le108(\textstyle\sum_i r_i)^2+3240\sum_i r_i^2 . \tag{5}
$$

可以在实基上展开 $\mathcal I_3(t)\overline{\mathcal I_3(t)}$。零、二、四、六阶的积公式系数分别为 $6,18,9,1$。二、四阶对称化前的张量范数平方均为 $\sum r_i^2$，贡献不超过 $(2\cdot18^2+24\cdot9^2)\sum r_i^2$。六阶的 20 种三腿划分中有两项付 $\|t\|^4$，其余 18 项至多付 $\sum r_i^2$。这是把 $t$ 当作一腿与两腿之间的矩阵 $M$，混合的共轭排列若出现非伴随收缩，以 $\|M^\top M\|_F^2\le\operatorname{tr}[(MM^*)^2]$ 及对应行列交换式控制。故该阶至多 $36(2\|t\|^4+18\sum r_i^2)$。加回常数得 (5)。这一步包括实场的复 Fourier 坐标。

对 (4)，$W_j$ 的纯三阶张量是 $\sqrt{p_u p_v p_w}/6$ 乘 $u+v+w=j$ 的指示，另有线性项 $(\tfrac12\sum_k p_k-a) X_j$。这里包含全部零模式。程序用 (5) 和线性四范上端 $3^{1/4}\sqrt{p_j}$ 作三角，再对向量二范平方按各腿四范平方求和，按 $2.74$ 的密度比传回 Gibbs。$a=1.858$ 很接近 $\tfrac12\sum p_k=1.85774656\ldots$，这使 Wick 线性余项接近零。真实四次力仍在 (4) 中。

## 7　初值、复算与用途

$\|b_0\|_2\le .00960804$ 用 [已冻结的价格](../tangent/price.txt)。[energy.py](energy.py) 的 b4 还给出 $\|b_0\|_4<.128$。写场的零坐标 $m$、非零部分 $y$、$r=\|y\|^2$。按 [原参数](../tangent/warrant_fix.py)，$\ell\le .16801+.03133r$，$q=1+r/2$，$0\le b_1\le \ell^2/(2q)\le.0142+.000982r$，$\ell/q\le.16801$。非零三次多项式记为 $U$，[其高斯四矩上端](../tangent_source/diagram.txt) 小于 $.00009940$。$\int |y|^3\le \sqrt{42.508}\,r^{3/2}$，故实际初速度绝对值至多

$$
 .16801|U|+(.0142+.000982r)(|m|+2.18\sqrt r).
$$

程序用高斯 $r$ 的八矩递推、$m$ 的八矩、$U$ 的四矩及 Gibbs 密度比，按 Hölder 得数。$v_0$ 初值范数至多 $4|A_0(0)|\|m\|_4\|\|b_0\|\|_4$。这里只在初值使用额外的仿射速度证书，所有后窗矩共用 [源的事件和算术条件](../tangent_source/PROOF.md)，不新增风险。

仓库根执行下列命令。先按上游说明核验 forcing、T4、径向高阶与 Gibbs 事件。程序只再取其现用的固定输入，不重新抽样。

    python -B -X utf8 goal03r4_next/tangent_radial/formula.py
    python -B -X utf8 goal03r4_next/tangent_radial/diagonal.py
    python -B -X utf8 goal03r4_next/tangent_radial/checks.py

[diagonal.py](diagonal.py) 使用 [power.better](../tangent_source/power.py) 和 [curved](../tangent_source/curved.py) 的逐时同号矩。输出表中第 $i$ 行的 current axis RMS 是加入第 $i$ 步前的 $G_i$，四个累计分项显示加入该步后的值。二者有一行错位。主表的正式上端使用区间断言，普通浮点只打印。

若真实速度门的条件矩阵有同一支撑
$c_r(1-r_i)R_i^2+c_0\|b_i\|^2+c_H\|b_i^\perp\|^2+c_A\|A_0 b_i^\perp\|^2$，
这些非负系数可直接作用于 [主表](PROOF.md)。仅在九个固定场的数值检查无法授权这一操作。残差场的尾、源与速度的交叉、真实拒绝原子及初态误差仍需分别控制。未改变启动实验和时间步。
