# 径向恒等式允许任意横向操控真实噪声

[前向有号公式](SIGNED_PATH_ZH.md)对一条切向追踪末端投影。本篇直接沿真实场考察由终态决定的梯度方向。得到另一条精确恒等式。**对每盒、每个时长，只要沿径向的控制规则选好，其余所有正交方向的噪声漂移可任意指定，整段的总损耗期望保持不变。** 这不限于小扰动。方向本身要跟随真实梯度方程，包含与原场完全同源的角扩散。本文没有将这种自由放宽为可以把场钉在任意位置。

全篇沿用[原 M1 记号](SIGNED_PATH_ZH.md)。固定 $T>0$，取 $G=I-sK,\ M=G^{-1},\ .0648<s<1/4$，$\sigma=\sqrt{2/V}$，$f(X)=\langle e,X\rangle$，$\|e\|=1$。设
$$
 U(t,x)=G\partial P_{T-t}f(x),\quad r=\|U\|_M,\quad u=U/r,\quad
 h=\sigma\partial\log r,\quad Z=\sigma\partial u,\quad
 L=\tfrac12\operatorname{tr}(Z^\top M Z).
$$
方向及相应导数只在 $r>0$ 定义。$h$ 是噪声坐标中的向量，$Z$ 是从噪声到方向的矩阵，$u^\top M Z=0$。再设
$$
 J^\dagger=G J^\top M,\quad
 \lambda=\langle Mu,Ju\rangle,\quad B=\beta-\lambda\ge0,\quad
 A_T=E_\mu r(0,X_0)^2,\quad r_e=\|e\|_G .
$$
$B$ 含实际三次项与主动项，非负来自 [R153](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)。$r(t,x)\le r_e e^{\beta(T-t)}$ 由真实切向上界和范数对偶得出。

## 1. 定理

令 $A_T>0$，初态按
$$
 d\nu=r(0,x)^2\,d\mu/A_T
$$
选取。以 $\nu$ 和原 Brownian 运动为参考，任取可预测实数 $p$ 和向量 $F$，满足
$$
 \tfrac12+\delta\le p\le C,\qquad F\cdot h\ge0,\qquad
 \int_0^T\|F\|^2dt\le C
$$
其中 $\delta>0,\ C<\infty$ 可依赖本盒和本时长，在 $r$ 首次达零前要求即可。于是存在绝对连续路径律 $Q$，初态仍为 $\nu$，全程 $r>0$，且在该律下
$$
 \begin{aligned}
 dX_t&=[b(X_t)+\sigma(p_t h_t+F_t)]dt+\sigma\,d\widehat W_t,\\
 du_t&=[-J^\dagger u_t+(\lambda_t-L_t)u_t+
                  Z_t((p_t-1)h_t+F_t)]dt+Z_t\,d\widehat W_t,\qquad
 u_T=G e/r_e .
 \end{aligned}                                                    \tag{1}
$$
$\widehat W$ 是同一个标准 Brownian 运动。全部 $h,Z,u$ 取自**原**无控制半群，在受控路径上求值。精确地，
$$
 \boxed{\quad
 \frac12\log A_T=\log r_e+\beta T-\frac12 H(\nu\mid\mu)
 -E_Q\int_0^T [B+L+(p-\tfrac12)\|h\|^2+F\cdot h]dt .
 \quad}                                                           \tag{2}
$$
也可从任意 $x$ 满足 $r(0,x)>0$ 出发，此时把左边换为 $\log r(0,x)$，右边删去初态熵项。故在 $F\cdot h=0$ 时，无论用多大代价移动其余方向，右边积分的期望都相同。只要对某一种控制证明足够的严格下界，即可控制原半群。

## 2. 到零边界与真实漂移

沿无控制轨道，反向方程求导给出 $dU=-J^\dagger U\,dt+\sigma(\partial U)dW$。有限时间的流导数及局部 Itô 使用与[前向公式](SIGNED_PATH_ZH.md)相同。因为 $\sigma\partial U=r(u h^\top+Z)$，范数的二次微分与单位方向的商法则给
$$
 \begin{aligned}
 d\log r&=(-\lambda+L-\tfrac12\|h\|^2)dt+h\cdot dW,\\
 du&=[-J^\dagger u+(\lambda-L)u-Zh]dt+Z\,dW.
 \end{aligned}                                                     \tag{3}
$$
先给定初值 $x$。令 $\eta=ph+F$，在 $r$ 降到 $1/j$、$\|X\|$ 到 $j$ 或 $\int_0^t\|h\|^2ds$ 到 $j$ 的最早时刻停止，不超过 $T$，记 $\tau_j$。用停后的 $\eta$ 即停前沿用、停后置零作随机指数变换，其积分平方有确定上界，给出概率律 $Q_j$。直到停时有 $dW=d\widehat W+\eta\,dt$。写
$$
 D_t=\log r_e+\beta(T-t)-\log r(t,X_t)\ge0,\qquad
 C_t=B+L+(p-\tfrac12)\|h\|^2+F\cdot h\ge0.
$$
(3) 变成
$$
 D_{t\wedge\tau_j}=D_0-\int_0^{t\wedge\tau_j} C_sds
                 -\int_0^{t\wedge\tau_j} h_s\cdot d\widehat W_s.   \tag{4}
$$
特别地 $E_{Q_j}\int_0^{\tau_j} C_sds\le D_0$，故 $E_{Q_j}\int_0^{\tau_j}\|h\|^2ds\le D_0/\delta$。

$Q_j$ 的相对熵等于 $E_{Q_j}\int_0^{\tau_j}\|\eta\|^2 ds/2$，因而一致有界。停时密度构成一致可积的鞅，极限定义 $Q$，在每个停前与 $Q_j$ 一致。由 (4)，$r$ 触及下阈值而最先停止的概率至多 $D_0/\log(j r_e)$，积分平方先停的概率至多 $D_0/(j\delta)$。$Q$ 绝对连续于原路径律，故不会发生场在有限时间爆炸。于是 $Q$ 下几乎必然最终 $\tau_j=T$，且 $r$ 从不达零。停前变换拼合给 (1)。由单调收敛 $E_Q\int_0^T\|h\|^2ds\le D_0/\delta$，所以 (4) 最后一项至终点仍为真鞅。$D_T=0$ 确定，故 $D_0=E_Q\int_0^T C_sds$。最后按初态混合，用 $E_\nu\log r(0,X_0)=(\log A_T+H(\nu\mid\mu))/2$ 得到 (2)。有界的 $r(0,\cdot)$ 和 $r^2|\log r|$ 保证初态各项可积。

## 3. 固定负质量下的共同必要条件

若 $\chi_e$ 发散，按[前向公式第 4 节](SIGNED_PATH_ZH.md)选取同一组 $T\to\infty$ 和体积使 $\log A_T\ge-o(T)$。对**每一种**上述可预测干预，都有
$$
 \frac{H(\nu\mid\mu)}{2T}
   + E_Q\overline{B+L+(p-\tfrac12)\|h\|^2+F\cdot h}
              \le \beta+o(1).                                       \tag{5}
$$
横线为时间平均，$o(1)$ 对所有干预相同。

* 当 $p=1,\ F=0$，方向直接按 (1) 中不含 $Z$ 乘漂移修正的方程演化。$L$ 与径向导数的损耗来自同一 Hessian。实际有
$$
 r^{-1}\sigma\partial^2 P_{T-t} f=M(u h^\top+Z),\qquad
 Z u=G h-u(h\cdot u),
$$
第二式由第一式的对称性和 $u^\top M Z=0$ 得出。因此 $2L\ge\|G h-u(h\cdot u)\|_M^2/\|u\|^2$。
* 当 $1\ll p\ll V$ 是盒依赖常数，且 $\int_0^T\|F\|^2dt=o(VT)$ 有确定上界，实际场路径的条件熵至多 $O(pT)+o(VT)=o(VT)$。因此[全场热约束](../stationary/OCCUPATION_ZH.md)仍适用，同时 $E_Q\overline{\|h\|^2}=O(1/p)$。
* 给定任意有界可预测向量 $v$，可取 $F=c\,v\,\operatorname{sign}(h\cdot v)$，得到 $c E_Q\overline{|h\cdot v|}\le\beta+o(1)$。也可在 $h\ne0$ 取 $F=c(I-hh^\top/\|h\|^2)v$，在 $h=0$ 直接取 $cv$。$c$ 可任意大。后者使横向漂移的直接成本严格为零。两种选择一般得到不同的场路径律，不能在一个固定的原路径上同时令所有 $h\cdot v$ 消失。

要绝对排除发散，仍须证明存在某一允许干预能迫使 (5) 左边严格超过 $\beta$。无限制的横向漂移沿 $\log r$ 的水平面运动，若所需方向恰为法线，直接加大振幅并不会产生所需变化。这里给出了可检验的干预自由与其真实约束，未预设水平面的几何结构。
