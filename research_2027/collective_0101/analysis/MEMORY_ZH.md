# 两种真实记忆与集体临界判据

**主要结果。** 同一起点、独立热浴的两份原系统，分别观察场与平方场的共同变化。若这些记忆在热力学极限后消失，任意占频点比例趋零的集合都不可能承担有限比例的等时场能量。在这一分支，假如峰值易感度发散，反馈中所有纯二点配对在峰值尺度上同时消失，无需预设临界指数或幂律包络。还可以完整删去一个持续扩大的红外块。[上一份路径估计](ERASE_ZH.md)所需的两个谱条件都从同一个动力学性质推出。

若这一性质失败，则即使全部未来噪声都独立重抽，局部观测也在任意长但固定的物理时段后保留严格正的初态可预测方差。后一个分支迫使原标量半群失去体积一致指数衰减，但仍需区分相共存、慢化或其他记忆来源。本文不预先排除任一分支。

## 1. 两种真实复制与有号平方恒等式

沿用[原 M1](ERASE_ZH.md)，空间用 Haar 平均，$D=1/V$。写 $X_t=\Phi_t(X_0,W)$，$X_0\sim\mu$ 与热噪声 $W$ 独立。对实向量观测 $f$ 定义
$$
 \begin{aligned}
 C_f&=E\|f(X)-Ef(X)\|^2,\\
 I_f(t)&=E\|P_t f(X_0)-Ef(X)\|^2,\\
 N_f(t)&=E\|E[f(X_t)\mid W_{[0,t]}]-Ef(X)\|^2,\\
 H_f(t)&=C_f-I_f(t)-N_f(t).
 \end{aligned}
$$
$I$ 是同初态独立热浴的中心化交叉内积，$N$ 是独立稳态初值共用热浴的中心化交叉内积。两条件期望的中心化部分正交，故 $H\ge0$，它是去掉这两部分后的均方。记 $A_t=\partial_{X_0}(f\circ\Phi_t)$。对光滑多项式观测，在每个固定盒、每个有限时段有
$$
 \boxed{\quad
 -I_f'(t)=2D E\|E[A_t\mid X_0]\|_{\rm HS}^2,\qquad
 N_f'(t)=2D E\|E[A_t\mid W_{[0,t]}]\|_{\rm HS}^2 .\quad}           \tag{1}
$$
两次都是先按不同变量作有号平均，再平方。没有用切向平方期望替换它们。

第一式由不变律施于 $\|P_t f\|^2$ 与初值微分得出。第二式可直接由原始噪声逐段揭示。把终点固定于时刻 0。从 $-t$ 开始给出热历史，给定这段历史后 $X_{-t}$ 仍服从 $\mu$。向前额外揭示长度 $h$ 的较早噪声，令 $g_*(x)=f(\Phi_t(x,W_{[-t,0]}))$。条件期望的增量为
$$
 \int [g_*(\Phi_h(x,\widetilde W))-g_*(x)]\,\mu(dx)
 =\sqrt{2D}\left(\int\partial g_*\,d\mu\right)\widetilde W_h+O_{L^2}(h).
$$
这里 $\widetilde W$ 是较早的独立增量。余项用固定盒 Itô 公式，漂移积分为 $O_{L^2}(h)$，梯度的增量均方为 $O(h)$。这些估计可先截断，再用真稳态任意固定阶矩和原流的一至三次初值变分取极限。固定盒的一次变分有全局指数上界，后两次由有限时长变分公式至多需要多项式矩，常数可依赖盒与 $t$。新增量与已揭示部分正交，取平方除以 $h$ 得第二式。右端随 $t$ 连续，故右导数已足够。负时间只是时间平移，不反转原动力学。

还有一条**全矩阵有号等式**。用 $X_t,Y_t$ 表示独立初值共用热浴，$\Delta=X_t-Y_t$，$J_t=\partial_{X_0}\Phi_t$，$\bar J_t=E[J_t\mid W]$。对任何确定性实矩阵 $M=M^\top$，
$$
 \boxed{\quad
 -E\langle M\Delta,b(X_t)-b(Y_t)\rangle
        =2D E\,\mathrm{tr}(M\bar J_t\bar J_t^\top).\quad}             \tag{2}
$$
对 $M\ge0$ 将第二式用于 $M^{1/2}X$，注意 $C_f-N_f=E\langle M\Delta,\Delta\rangle/2$，共用噪声使差为有限变差，再按线性延拓。特别地**每个时刻**联合漂移的平均耗散矩阵半正定，包括原主动项与三次割线的相关性。若 $M=I,\ A=(X_t+Y_t)/2$，则
$$
 9 E\|\nabla\Delta\|^2+
 E\int\!\left(A^2/6+\Delta^2/72-aKA-\beta\right)\Delta^2
       =2D E\|\bar J_t\|_{\rm HS}^2\ge0 .                            \tag{3}
$$
因同一尖球内配对，$P$ 精确消去。主动项用 $2\int\Delta\nabla A\cdot\nabla\Delta=\int KA\,\Delta^2$。该式要求独立稳态初值和共用热浴。右侧可能趋零，仅凭非负性不能推出严格回复率。

## 2. 从真实局部记忆排除稀疏谱聚集

取 $f_1(X)=X,\ f_2(X)=X^2$，后者不投影，记 $\mathcal I_R(t)=I_{f_1}(t)+I_{f_2}(t)$。由平移对称性，这也是在同一指定空间点测量两份独立热浴轨迹，分别对场和平方场取交叉协方差之和。记
$$
 b_p=E|(X^2)_p-z{\bf1}_{p=0}|^2,\quad
 A_R(\theta)=\sup_{|S|\le\theta V}\sum_{p\in S}(c_p+b_p),\quad
 \mathcal E_R(t)=\tfrac12 E\|X_t-Y_t\|^2
$$
其中最后一项取独立初值共用热浴。对任意确定频率集合 $S$，所有 $t\ge0$ 有
$$
 \boxed{\quad A_R(\theta)\le\mathcal I_R(t)+C\theta\int_0^t e^{2\beta r}dr .\quad} \tag{4}
$$
确实，按 (1) 第一式从 0 积分。单个输出 $p$ 的场导数二范数至多分别为 $1,2\|X\|$。原真实流导数算子范数由 [R153](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) 至多为 $e^{\beta r}/\sqrt{.88}$，对条件平均用 Jensen 及平稳性。逐系数相加即得 (4)，可取 $C=2(1+4z)/.88$，复系数按实虚相加。

特别地，如果 $A_R(\theta_R)\ge\epsilon>0$ 且 $\theta_R\to0$，则同一真实局部记忆在整个 $0\le t\le\log(1/\theta_R)/(4\cdot.234)$ 上至少为 $\epsilon-o(1)$，包含平方场在内。因为 $C_{f_1}+C_{f_2}$ 一致有界，这排除了标量半群在全部中心化二范数上的一致指数衰减。此处只将各实坐标的不等式相加，并未要求这些观测自身构成 Markov 过程。

以下还需要一个只用场的版本。对 $S$ 中的 $c_p$ 单独求和，右端的 $\mathcal I_R(t)$ 可直接换成 $\mathcal E_R(t)$，因为 $I_{f_1}\le C_{f_1}-N_{f_1}$。单个 $b_p$ 也有
$$
 b_p\le C\mathcal E_R(t)+Ce^{-cV}+CD\int_0^t e^{2\beta r}dr .          \tag{5}
$$
将该坐标的 $I$ 用共用噪声下的两解差平方期望之半控制，利用
$|(X^2-Y^2)_p|^2\le2(\|X\|^2+\|Y\|^2)\|X-Y\|^2$
和[径向尾界](../collective/BLOCK_ZH.md)即可。

## 3. 对峰值易感度的结论

设 $s^2=\max_p c_p$，$V s^2\to\infty$。对任一序列，若有
$$
 \lim_{t\to\infty}\limsup_R\mathcal I_R(t)=0
 \qquad\text{或}\qquad
 \lim_{t\to\infty}\limsup_R\mathcal E_R(t)=0,                        \tag{6}
$$
则有
$$
 \boxed{\qquad g\to0,\qquad \sum_p c_p^2=o(s^2).\qquad}              \tag{7}
$$
第一式由 (4) 或 (5) 对单个坐标同时取上确界，再先取盒长后取时长得到。对于任意固定 $\delta>0$ 取 $S=\{p:c_p\ge\delta s^2\}$，其大小至多 $C/(\delta s^2)=o(V)$。按同一次序取极限，得到 $\sum_S c_p=o(1)$。于是
$\sum c_p^2/s^2\le\sum_S c_p+\delta\sum_p c_p$，令 $\delta\downarrow0$ 得证。

故在 (6) 任何一个条件下，可将所有峰值量级坐标中的任意指定有限个、全部第一壳和向外足够慢增长的完整壳一起删去。只须再将达到上述峰值的一对放入被删集合。由[路径估计 (1)](ERASE_ZH.md)，若目标峰值的标准化一阶绝对矩不塌缩，它在剩余场中需要同阶的三至六阶连通贡献。若还满足该文 (2) 的相对四矩界，则其整条归一谱由这些有号非高斯项重现。若考察特定零模或第一壳，需确认其方差与峰值可比。没有把任一高频异常直接认作红外临界。

**反向的可证伪结论。** 若 $g$ 或 $\sum_p c_p^2/s^2$ 有正的下极限，则沿子列在每个固定时间，$\mathcal I_R$ 和 $\mathcal E_R$ 都有同一个与时间无关的正下界。把 (3) 在趋长但增长足够慢的时间窗上平均，右端至多 $C_{f_1}/T\to0$，左端的 $E\|\Delta\|^2$ 则全程离零。此时得到的是两份**有限振幅**真实稳态之差的联合平衡，连同 $\Delta^4$ 项都不能省去。该结论不依赖临界峰的分布形状。

(6) 只要求无永久记忆，允许幂律慢化，不要求任何体积一致的正谱隙。若 (6) 不成立，仍不能反推必有宏观单模或稀疏聚集。若 (6) 成立，剩余的连通反馈也可能足以产生临界峰。本文区分两种物理障碍，未宣称已决定原深质量临界性。

## 4. 共用热浴的场距离衰减也排除整个平方场的稀疏聚集

上文 (5) 只用到一个平方场系数。实际上有总量界
$$
 \boxed{\quad \mathcal I_R(T+1)\le
      \mathcal E_R(T)+C\sqrt{\mathcal E_R(T)} .\quad}               \tag{8}
$$
取 $M=(I-.065K)^{-1}$，$U(t)=E\|\Delta(t)\|_M^2/2$。由[真实全振幅割线式 (4)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/moving_static/EXPLICIT_ZH.md)，
$$
 U'(t)\le2\beta U(t)-.00932 E\int\Delta^4 .
$$
由 (2) 对 $M$ 的有号等式，$U(t)$ 本身单调不增，故在 $[T,T+1]$ 积分有
$$
 \int_T^{T+1} E\int\Delta^4\,dt
 \le (1+2\beta)U(T)/.00932\le C\mathcal E_R(T).
$$
由 $I_{X^2}(t)\le E\int(X_t^2-Y_t^2)^2/2$，对时间、空间和路径一起用 Cauchy 及两个稳态边缘的四矩，得该记忆在此区间的积分至多 $C\sqrt{\mathcal E_R(T)}$。再用 $I$ 的单调性即得 (8)。因此 (6) 的第二个条件同样足以令任意 $o(V)$ 个频点上的场和平方场总质量都趋零。这里没有把两个记忆消失条件说成等价。
