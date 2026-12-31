# 由真实热噪声排除小幅慢速度的集中

本篇证明[体积一致界](UNIFORM_ZH.md)式 (6)。沿该文 (3) 的假设序列，使用 (2)、(4)、(5)、(7)，固定 $A\ge1$。隐常数可依赖 $A$。本篇使用的比较规模和末窗为
$$
 B=C^2H,\qquad h=C^{-1/3},\qquad I=[0,T-h].
$$
只取足够大的 $C$。记 $\mathbb E_*$ 表示对 $t\in I$ 积分（不除以长度），并对以下相应概率及网格平移平均。每个 $t$ 单独使用一段长 $h$ 的平稳正向轨道，按末态 $F_t(X_h)$ 倾斜。在抽取标记前，$X_s$ 边缘为 $\nu_{t+h-s}$，$U_s=v_{t+h-s}(X_s)$ 满足正文 (5)。尤有
$$
 \mathbb E_* \int_0^h\int (|X_s U_s|^2+|\nabla U_s|^2+D|\partial v_{t+h-s}(X_s)|^2)\,d\lambda\,ds
 \lesssim hH/C .                                                       \tag{1}
$$
相同被积量只取末端再对 $t$ 积分，界为 $O(H/C)$。

## 1. 选点的联合代价

每边 $m=\lceil4 R\rceil$ 个等距点，整张格网均匀随机平移，记点为 $y_i$。平均后的点求和等于 $m^3/V$ 倍 $\lambda$ 积分。对于任意保留场，**每个固定平移**的点值平方和也是同倍数的平方积分，这是无混叠的正交关系。

在末态按 $u_i=U_h(y_i)$ 独立抽取 Bernoulli 标记，概率
$$
 p_i=\frac{C^2 u_i^2}{1+C^2u_i^2}.
$$
以 $S$ 表示选中集合，$\mathbb E_* |S|\le K_0 B$。将证明 $\mathbb E_*|S|=o(B)$。在 $|u_i|\le1/C$ 时 $p_i\ge C^2 u_i^2/2$，所以这蕴含正文 (6)，未用的末段长 $h$ 由 $\sup J_t\lesssim H/C$ 支付。

固定 $t$ 和格网，$q_S(X)$ 是给定末态的集合概率。记 $\pi_S=\mu(F_t q_S)$，只取正质量标记，$g_S=F_t q_S/\pi_S$。由乘积概率的得分正交，
$$
 \sum_S\pi_S D E_\mu\frac{|\partial g_S|^2}{g_S}
 \le J_t+4 C^2 D E_{\nu_t}\sum_i|\partial v_t(X,y_i)|^2 .                \tag{2}
$$
确实 $\sum_S\partial q_S=0$，每个概率的导数平方除以 $p_i(1-p_i)$ 至多 $4 C^2|\partial v_t(y_i)|^2$。密度为零处可用平方根形式或把 $p_i$ 替换为 $\epsilon+(1-2\epsilon)p_i$ 再取极限。用 (4) 与格网平均，(2) 的时间积分平均为 $O(H+C H)=O(B/C)$。故
$$
 \int_I E_{\rm grid}\sum_S\pi_S {\rm Ent}_\mu(g_S)\,dt\lesssim B .        \tag{3}
$$
这里联合使用所有标记的似然，完全不按盒内位置数付对数代价。

给定标记后，轨道恰为按 $g_S(X_h)$ 倾斜的平稳路径。初态密度为 $P_hg_S$，条件于初态的平均路径相对熵等于
$\operatorname{Ent}_\mu(g_S)-\operatorname{Ent}_\mu(P_hg_S)$。由正文 (4) 的梯度计算（此处只用其粗增长界），该差不超过 $K_0h$ 倍 (2) 中相应的 Fisher 量。也可用从单点出发的高斯对数 Sobolev 与正文 (2) 的同步差界。沿倾斜轨道，在原漂移外加 $\sqrt{2D}\theta_s$，以新的 Brownian 运动驱动，得到
$$
 \mathbb E_*\int_0^h |\theta_s|^2 ds\lesssim hB/C.                        \tag{4}
$$
这是密度鞅 $P_{h-s}g_S(X_s)$ 的 Itô 对数公式，先停在严格正的有界区间再取极限，能量上界由熵给出。**此时的控制含标记，不能再把正文 (5) 的噪声当成给定标记后的 Brownian 运动。** 后面用 (5) 时先去掉标记。

## 2. 两种同噪声比较

给定 $t$、格网、$S$，以正文 (7) 的运输代价耦合倾斜起点与独立于标记分布的 $\mu$ 边缘，随后在 (4) 的新噪声上运行无控制参考 $Z$。由 (3)、初端熵不增，$\mathbb E_*\|X_0-Z_0\|_\lambda^2\lesssim CB$。对差用正文 (2) 和二次 Young，再用 (4)，得
$$
 \mathbb E_* \int_0^h\int |X_s-Z_s|^4\,d\lambda\,ds\lesssim CB.
$$
取非负核 $L_i(y)=K_1(1+{\rm dist}(y,y_i))^{-10}$，距离为物理距离。因固定格距，$\sum_i L_i$ 一致有界，$\int L_i(1+{\rm dist}^2)d\lambda$ 亦有界。$Z_s$ 在每个固定标记下为稳态，单点四矩一致有界，故
$$
 \mathbb E_* \sum_{i\in S}\int_0^h\int L_i |X_s|^4\,d\lambda\,ds
 \lesssim CB+h\mathbb E_*|S|\lesssim CB .                              \tag{5}
$$
这是时空四阶界，未假设任意倾斜下的单点四阶矩。

另取同一个倾斜起点，仍用 (4) 的新噪声，从头撤掉附加控制，得到 $X^0$。这是给定起点与标记后**原转移**的解。由正文 (2) 的粗上界和 Cauchy，
$$
 \mathbb E_* \sup_{s\le h}\|X_s-X_s^0\|_\lambda^2
 \lesssim h\mathbb E_*\int_0^h |\theta_s|^2 ds\lesssim h^2B/C .          \tag{6}
$$
因此
$$
 \mathbb E_* \sum_{i\in S}|X_h^0(y_i)|^2
 \lesssim h^2 B/C + \mathbb E_*\sum_i C^2 |u_i X_h(y_i)|^2
 \lesssim B/C=o(hB).                                                   \tag{7}
$$
第一项用无混叠格网和 (6)，第二项用随机平移和末端形式的 (1)。

## 3. 在选中点向前追溯速度

取固定实偶光滑 Fourier 乘子 $J$，在 $|k|\le1/4$ 为 1，在 $|k|\ge1/2$ 为零。$w_{i,s}=(JU_s)(y_i)$。卷积核 $j_i$ 按 $d\lambda$ 归一，连同固定阶导数均由 $L_i$ 上包（可放大 $K_1$），由欧氏光滑核周期化得到。这样做只改变测试，不改原投影。格网平均、(1) 与 $\|(J-I)U\|\lesssim\|\nabla U\|$ 给
$$
 C^2\mathbb E_*\sum_i |w_{i,h}-u_i|^2\lesssim B/C .                     \tag{8}
$$
在未选点的路径律上，正文 (5) 使 $w_{i,s}$ 的鞅部分 $N_{i,s}$（从零开始）满足
$$
 C^2\mathbb E_*\sum_i\sup_{s\le h}|N_{i,s}|^2\lesssim hB/C .             \tag{9}
$$
这由 Doob 平方界、$J$ 的有界性和 (1) 得到。鞅可定义为 $w$ 增量减去下述路径漂移积分，抽取标记后仅作为路径泛函。

记 $A_{i,s}=\int L_i(|X_s U_s|^2+|\nabla U_s|^2)d\lambda$，$Z_{i,s}=\int L_i X_s^2d\lambda$。则漂移 $b_{i,s}=-\langle U_s,Db(X_s)j_i\rangle_\lambda$ 满足
$$
 |b_{i,s}|\le \beta |w_{i,s}|+K_2 A_{i,s}^{1/2}(1+Z_{i,s}^{1/2}).        \tag{10}
$$
这里线性二阶项分部一次，三次项配成 $X_s U_s$ 与 $X_s j_i$。主动项分部为 $2a\int X_s(\nabla U_s\cdot\nabla j_i+U_s\Delta j_i)d\lambda$，保留 $X_s U_s$。在两端测试均处球内时原投影可精确消去。

写 $D_i=\int_0^h A_{i,s}^{1/2}(1+Z_{i,s}^{1/2})ds$。则
$$
\begin{aligned}
 \mathbb E_*\sum_i \frac{p_i}{|u_i|}D_i
 &\lesssim \left(C^2\mathbb E_*\sum_i\int_0^h A_{i,s}ds\right)^{1/2}
 \left(\mathbb E_*\sum_{i\in S}\int_0^h (1+Z_{i,s})ds\right)^{1/2}\\
 &\lesssim B (h/C)^{1/2}(h+\sqrt{h C})^{1/2}=o(B).                    \tag{11}
\end{aligned}
$$
在 $u_i=0$ 处置零，首行用 $\sqrt{p_i}/|u_i|\le C$。次行第一因子用核重叠和 (1)，第二因子对 (5) 用 Cauchy。由 (8)、(9) 和 $p_i\le C^2 u_i^2$，选中点里 $|w_{i,h}-u_i|$ 或 $\sup|N_{i,s}|$ 超过 $|u_i|/16$ 的期望数量积分为 $o(B)$。由 (11)，$K_2D_i>|u_i|/16$ 的也为 $o(B)$。在其余选中点上，(10) 的 $\beta h\sup_s |w_{i,s}|$ 可吸收，故
$$
 |w_{i,s}|\ge |u_i|/2\quad(0\le s\le h).                               \tag{12}
$$
下称满足 (12) 的选中点为好点。这是用于估计的路径事件，不对它做转移条件化。

## 4. 好点的累积势不能大

对每个 $s$，先对格网平移平均，
$$
 E_{\rm grid}\sum_i\int L_i(y)|U_s(y)-w_{i,s}|^2d\lambda(y)
 \lesssim \|\nabla U_s\|_\lambda^2.
$$
确实，在 $y_i$ 插入 $U_s(y_i)$，一项用 $\|(I-J)U_s\|$，另一项用平移不等式 $\|U_s(\cdot+r)-U_s\|\le |r|\|\nabla U_s\|$ 和核的二阶矩。

在好点处，若 $|U_s(y)|<|u_i|/4$，则 $|U_s(y)-w_{i,s}|\ge |u_i|/4$。故此例外集在 $\mathbb E_*\sum_{i\ {\rm good}}\int_0^h\int L_i d\lambda ds$ 下的质量至多 $O(hB/C)$，使用给定完整轨道的选点概率上界 $C^2 u_i^2$ 和 (1)。在例外集上由 (5) 得 $X_s^2$ 的同一加权积分至多 $O(\sqrt h B)$。其余部分选点概率至多 $16 C^2 |U_s(y)|^2$，故用 (1) 和核重叠即得
$$
 \mathbb E_* \sum_{i\ {\rm good}}\int_0^h Z_{i,s}ds
 \lesssim (\sqrt h+h/C)B=o(B).                                        \tag{13}
$$
(6) 和核重叠说明将 $X_s$ 换为 $X_s^0$ 之后仍是 $o(B)$。记 $Q_i=\int_0^h\int L_i |X_s^0|^2d\lambda ds$。因被丢掉的点数期望积分为 $o(B)$，现在得到**全体**选中点的估计
$$
 \mathbb E_* \sum_{i\in S}\min(1,Q_i)=o(B).                            \tag{14}
$$

## 5. 原热噪声造成矛盾

给定 $S$、格网、$t$ 和起点 $x$，$X^0$ 用原转移。对该条件律，$\sqrt{Q_i}$ 在 Brownian Cameron–Martin 范数下 Lipschitz 常数 $\lesssim h$，因为 (2) 的同步比较给场差的 $\lambda$ 范数至多常数乘 $\sqrt h$ 乘路径平移范数，再在时间上取二范数。因此 $\operatorname{Var}_x\sqrt{Q_i}\lesssim h^2$。若 $E_x Q_i>10^{-3}$，则对充分小的 $h$，$E_x\min(1,Q_i)$ 有绝对正常数下界（对 $\sqrt{Q_i}$ 用 Chebyshev）。(14) 说明这样的起点与选中位置的总计数积分为 $o(B)$。

取 $a_i$ 为以 $y_i$ 为中心的保留空间单位向量，Fourier 系数由平移相位乘一个非负光滑截断再归一化。截断在半径 .8 内等于 1，半径 .95 外为零，值介于 0 和 1。与归一化点值再生核的重叠下限至少 $.8^3>.32$，且 $a_i^2/V\le L_i$，仍由光滑核周期化，必要时在开头放大 $K_1$。因而对剩余的起点和位置，
$$
 \int_0^h E_x\|X_s^0 a_i\|^2 ds\le E_x Q_i\le10^{-3}.
$$
由[原热噪声有号重叠](../response/TRUE_ADAPTIVE_ZH.md)第 1 节（其证明只使用最后 $h\le10^{-4}$，可直接以 $h$ 作终时），$E_x|X_h^0(y_i)|^2\ge h/2$。这里的条件只含起点和标记，不含 (12) 事件。对条件积分，(7) 迫使 $\mathbb E_*|S|=o(B)$，得证。
