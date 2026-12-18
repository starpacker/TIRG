# 时间反演投影对五帧误差的压缩

在真实的五帧窗口，时间奇测试对缓慢制备误差的灵敏度受一个有限时间耗散量限制。以原 48 步 T4 试探作起点，以下把其混号时间奇误差控制到 $0.011101806$，同时给出原受限方向支撑和 A 的直接 KL 预算。还没有证得试探本身在相机上的条件范数够小，保留已公布的四端。这里只讨论被动 Gibbs 启动的离散原电影。稳态障碍与连续生成元的区别在 [MEMORY.md](MEMORY.md)。

## 1　共同参考与终端条件

用 [H(.55)](../b_time/PROOF.md) 逐个场截短主动力大小，保留真实接受和拒绝分支。正、负号各固定整部电影。$P$ 是原被动 MH，$R$ 是从 $\pi$ 启动的被动律，既指包含候选、门和独立噪声的联合律，也指其五帧边缘。只在辅助似然里保留被拒提议，不把它视作相机变量。以下 $L^2$ 在 $R$ 或 $\pi$ 上，时间倒序记 $\mathcal R$。所有场反号包含读出噪声的反号，它和 $\mathcal R$ 对易。

记 $X=X_{48}, X'=X_{64}$，$Gf=E_R[f(Y)\mid X]$。$G_m,G_d$ 为其在时间偶、奇电影函数上的限制。被动可逆、同噪声给

$$
G_m^*h=\tfrac12 E_R[h(X)+h(X')\mid Y],\qquad
G_d^*h=\tfrac12 E_R[h(X)-h(X')\mid Y].
$$

由投影收缩，令 $T=(I-P^{16})/2$，

$$
G_mG_m^*\le I-T,\qquad G_dG_d^*\le T,\qquad 0\le T\le I/2.       \tag{1}
$$

$P$ 不必是正半定算子。相机保留全部时间相关性。若把五帧视为独立，(1) 中的 $P^{16}$ 不再正确。

令 $H$ 为正号比较核，$\rho_i=(H^\dagger)^i1$ 是相对于 $\pi$ 的密度，$w_i$ 是 [原试探](../../goal03r3/weakdual/test.md)，$w_0=1$。$x_i=\rho_i-w_i$，其场反号偶、奇部分为 $x_{i,e},x_{i,o}$。取 $w=w_{48}$。从 $X$ 开始的后 16 步两个似然为 $L_\pm$，写 $L_e=(L_++L_-)/2,\ L_o=(L_+-L_-)/2$。定义相对于被动电影的两个投影

$$
p_H=E_R[\rho_{48,e}(X)L_e+\rho_{48,o}(X)L_o\mid Y],
\quad p_w=E_R[w_e(X)L_e+w_o(X)L_o\mid Y].
$$

$w$ 可带符号，不能当概率归一化。$p_H,p_w$ 对整体反号均不变。设 $\delta=p_H-p_w$，任一函数下标 $m,d$ 表示按 $\mathcal R$ 的偶、奇部分。被动后窗只把此节的 $L_e,L_o$ 换为 1,0，制备仍用 H。无下标后窗取实际的 H(.55)。

固定 $D=.55,\ b=D/32$。第 $j$ 步在被动背景下的标准新噪声为 $\xi_j$，$\theta_j=\sqrt{h/2}\, f_{\rm cap}(X_j)$，$\gamma_j=\|\theta_j\|^2\le b$。各步乘数 $\exp(\pm\theta_j\cdot\xi_j-\gamma_j/2)$。令 $S=\sum\theta_j\cdot\xi_j$，$\Gamma=\sum\gamma_j$。对两号在物理场反号后配对，并用每一条件行的高斯积分，

$$
 E_R\{[x_{48,e}(L_e-1)+x_{48,o}L_o]^2\}
 \le B=(\cosh(16b)-1)\|x_{48,e}\|^2+\sinh(16b)\|x_{48,o}\|^2.     \tag{2}
$$

**使用 (2) 的必要条件。** 给定 $X$ 后，正负号未来的 $L_\pm^2$ 不必等期望，奇偶交叉项不能单独扔掉。为验证上式，可在第 16 步后把钟 $\Gamma$ 补到 $16b$，用独立的一维标准正态乘上 $\exp(\pm\sqrt{16b-\Gamma}\,\xi_*-(16b-\Gamma)/2)$。给定完整原记录，其条件均值为一。对每个固定 $X$，所得两个分数是同一个 $N(0,16b)$ 的正负指数，因逐步条件特征函数和补钟恰好相消。补钟后二阶矩即右端，补钟前由条件 Jensen 上包。等价地，可直接使用这个两符号 Gram 矩阵的半正定支配。创新对 $X$ 条件均值为零，故与测试配对只需 $f-Gf$。被动后窗取 $B=0$。

求 $c_m\|\delta_m\|^2+c_d\|\delta_d\|^2$，$0\le c_m\le c_d$。令 $f=\sqrt{c_m}u_m+\sqrt{c_d}u_d$，两个 $u$ 分属时间偶、奇，$\|u_m\|^2+\|u_d\|^2\le1$。可同时限制整体反号偶，故 $Gf$ 也场偶。写 $\mathcal G=(\sqrt{c_m}G_m,\sqrt{c_d}G_d)$，$C=\operatorname{diag}(c_m,c_d)$。对 $0<\lambda<1/c_d$，令 $M=I-\lambda C+\lambda\mathcal G^*\mathcal G$。配对中首项是 $\langle x_{48,e},\mathcal G u\rangle$，创新项的绝对值至多 $\sqrt{B}\|f-Gf\|$。在直和空间作 Cauchy，并用 $\langle u,Mu\rangle+\lambda\|f-Gf\|^2\le1$，得

$$
 c_m\|\delta_m\|^2+c_d\|\delta_d\|^2
 \le \left\langle x_{48,e},\frac{A}{1+\lambda A}x_{48,e}\right\rangle+B/\lambda,
\qquad A=\frac{c_m(I-T)}{1-\lambda c_m}+\frac{c_dT}{1-\lambda c_d}.       \tag{3}
$$

确切地，令 $A_0=\mathcal G(I-\lambda C)^{-1}\mathcal G^*\le A$。乘回逆矩阵得 $\mathcal G M^{-1}\mathcal G^*=A_0(I+\lambda A_0)^{-1}$。逆序反转和 (1) 给 (3)，无需假设两个投影对易。

## 2　谱上逐步定价

沿 [原单步创新](../../goal03r3/adjoint/rank.md) 和 [时间对角设计](../spectral_envelope/SCREEN.md)，现将终端改成 (3)，不对试探做零模平移。记 $i=0,\ldots,47$，$r_i=H^\dagger w_i-w_{i+1}$。用被动一步实际输出 $Y'$ 与输入 $X_i$ 条件创新配对，包含拒绝原子。对偶、奇两个分量分别有

$$
 x_{i+1}=Px_i+\sqrt{I-P^2}\,v_i+r_i,\qquad
 (\|v_{i,q}\|^2)_q\le N(\|x_{i,q}\|^2)_q,
\quad N=\begin{pmatrix}\cosh b-1&\sinh b\\\sinh b&\cosh b-1\end{pmatrix}.
$$

这里是向量逐分量不等式。给定当前场，单步高斯乘数的偶、奇创新条件正交，方差分别为 $\cosh\gamma_i-1,\sinh\gamma_i$。对下一步函数 $h$，减去 $Ph(X_i)$ 后的平方范数为 $\langle h,(I-P^2)h\rangle$，由 Riesz 表示得式。$x_0=v_0=0$。从 [b_time](../b_time/cap.txt) 的 .55 两列及原 48 步时间形式重建

$$
\sum_{i<48}\|r_{i,e}\|^2\le E_e=6.97628544\cdot10^{-7},\qquad
\sum_{i<48}\|r_{i,o}\|^2\le E_o=3.141107333\cdot10^{-6}.
$$

代码 [inputs.py](inputs.py)，原值见 [inputs.txt](inputs.txt)。对正权 $\eta_q,w_{iq}^{*}$，后者只表示价格，令 $s=P^2$ 的谱变量，$s\in[0,1]$。置

$$
p_{1q}=1/\eta_q,\quad
 u_{iq}=\sum_j N_{jq}/w_{ij}^{*},\quad
p_{i+1,q}=\frac{s\,p_{iq}}{1-u_{iq}p_{iq}}+\frac1{\eta_q}+(1-s)w_{iq}^{*}.
$$

分母必须处处为正。三输入按正权 Cauchy 给

$$
\sum_q\langle x_{i+1,q},p_{i+1,q}(P^2)^{-1}x_{i+1,q}\rangle
 \le \sum_q[\langle x_{iq},(p_{iq}^{-1}-u_{iq})x_{iq}\rangle
       +\|v_{iq}\|^2/w_{iq}^{*}+\eta_q\|r_{iq}\|^2].
$$

创新项与 $-u_{iq}$ 相消或更小。最终左端不超过 $\eta_e E_e+\eta_o E_o$。对 (3) 只须乘以两分量上 $p_{48,q}$ 与其各自价格的乘积最大值，$T=(1-s^8)/2$。

[design.py](design.py) 只选权，不用浮点网格给结论。原 [权表](prices.tsv) 每列前两行是 $\eta_q\cdot10^6$，第三行是 $\lambda\cdot10^6$，后 94 行交替为 47 组 $w_{iq}^{*}\cdot10^5$。[verify.py](verify.py) 对全谱 8192 个闭区间用整数向上取整。每步先以上包替换 $p$，验证分母为正，再把剩下的仿射函数在两个端点取大。终价随 $s$ 单调减，取左端。由此连同上游事件得到下表，见 [verify.txt](verify.txt)。

|后窗与权 $(c_m,c_d)$|组合范数上端|
|---|---:|
|被动，$(0,1)$|.005255535|
|H，$(0,1)$|.011101806|
|H，$(1,1)$|.012635729|
|H，$(1/2,e^{.55}(1+\cosh(.30))/4)$|.011149356|

作为对照，不区分反演且直接按单符号场范数支付时上端约 .01933118。第一列的浮点搜索未在迭代上限前宣告最优，所有固定权的可行性由相同的全谱整数步骤另证。上述为方向积分误差，不能解释成相机 KL 或统计标准误。

## 3　接回真律

见 [CONTRAST.md](CONTRAST.md) 的两种接口。给出 T4 试探 $p_w$ 在原相机边缘上的二范控制后，允许付回 H 到真律、原受限支撑或直接 A 的非线性余量。无需证明 $p_w$ 非负，亦不把它当平稳密度。未求出的那一项仍是主要问题。

## 4　切向接口和复算

[切向接口](TANGENT.md) 使用两个不同的后窗，并按首帧和后续鞅差正交分组。它只在有符号的制备残差上支付第二个比较帽。沿切向公式，对同一台相机若首帧标准差不超过 .004，全后窗创新二矩和的平方根不超过 .02434868，已足以降低受限共同支撑。这是条件式，若后续另证满足才可改物理端点。

在仓库根依次运行，每份标准输出均有同名 txt 留档。保留 Python 断言。上游输入沿用先前已经复检的 T4、Gibbs 和球面文件，统计与浮点条件不变。

    python -B -X utf8 goal03r4_next/memory_response/inputs.py
    python -B -X utf8 goal03r4_next/memory_response/verify.py
    python -B -X utf8 goal03r4_next/memory_response/contrast.py
    python -B -X utf8 goal03r4_next/memory_response/split.py
    python -B -X utf8 goal03r4_next/memory_response/checks.py

[design.py](design.py) 和 [choose.py](choose.py) 只重建候选价表，各自产出独立的 design.tsv 文件，不覆盖冻结表。后者使用 [terminal.py](terminal.py) 的 [浮点筛选表](terminal.txt)。正式第二帽价格在 [split.py](split.py) 内以区间重新计算。每列验证为 47×8192 次二分量整数递推，附加的谱区间误差已向上计入。无新轨迹、确认集、GPU 或随机场。

[独立小模型检验](checks.py) 精确枚举隐藏三态、有真实拒绝的非对称提议链上 32 和 243 个带噪五帧读数。被动含负本征值，核对被动反演、两种驱动号的不同选择规则、两个 Gram 矩阵支配及反演奇记忆界。高斯一阶自回归用独立读出协方差矩阵，精确检查两个相关符号的首末线性投影。物理核并未换成这些小模型。对 [高次相位与同矩纤维](../../goal03r3/fiber_gap/PROOF.md) 只检验它们不能因低阶矩消失而在本证书免费。相位分量中角谐波 H 的正交二矩为 1/4，反演奇，频率 n 至少需 2n 个场因子。单模权 1+.2H 在分量概率 .001 下给读出前带标签的二范平方 .00001。此计算不是含噪边缘的下界。上述预算从未由两个见证的分布或有限阶矩推断候选的全电影投影范数。它需要对所有电影测试的配对恒等式及全部未积分能量。
