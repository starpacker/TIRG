# 尖球投影下的局部四次矩与点值控制

本节纯属确定性分析。$X$ 是实三角多项式，物理环面 $\Omega_R=[-\pi R,\pi R)^3$，保留频率 $|k|\le1$，$k\in R^{-1}\mathbb Z^3$，$P$ 是原正交尖球投影。**本节的空间积分用普通物理体积**，$\|\cdot\|_{p,\mathrm{av}}$ 才表示环面归一化范数。取 $\delta=5/6$，$d$ 是环面物理距离。

**结论。** 对 $R\ge60$ 有
$$
 \|X\|_\infty^4
 \le C \sup_y\int_{\Omega_R}(1+d(r,y))^{-\delta}|X(r)|^4dr
 \le C R^{3-\delta}\|PX^3\|_{2,\mathrm{av}}^{4/3}.\tag{1}
$$
第一步来自带限再生核。第二步需要内缩频率，使每个局部测试严格保留在原球中。对原 M1，$PX^3=18[(-9K+\beta)X+aP|\nabla X|^2-b]$，由 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 正时间后的统一矩界，以及带限 $\|\nabla X\|_{4,\mathrm{av}}\le C\|X\|_{4,\mathrm{av}}$，得到
$$
 \sup_{x,\ s\in[2/3,2]} (E_x\|X_s\|_\infty^2)^{1/2}\le C R^{13/24}. \tag{2}
$$
这是对任何初态的估计，仍含体积幂。它不使用尖球在非二次空间上的乘子范数。

## 1. 平移相关的单边下界

设 $F$ 是实 Schwartz 函数，频率支撑在半径 $\sigma$ 的球内，$e$ 是单位向量。则
$$
 \int_{\mathbb R^3} F(r)^3 F(r-z e)dr
 \ge c_\sigma(z)\int F^4,\qquad
 c_\sigma(z)=\cos(\min(\sigma|z|,\pi)).
 \tag{3}
$$
$F=0$ 时显然。否则左边除以 $\int F^4$ 得实 Schwartz 函数 $q(z)$，带宽 $\sigma$，$|q|\le1$ 且 $q(0)=1$。用 $|q'|^2\le\sigma^2(1-q^2)$，由 $\arccos$ 的变化量即得 (3)。

这里给出所用导数不等式的短证。对绝对值严格小于 1 的实三角多项式 $p$，次数 $n$，在一点匹配 $p$ 值且同向变化的平移 $\cos(nz+\theta)$。若 $|p'|>n\sqrt{1-p^2}$，两曲线之差在相邻余弦极值点之间本来各需一次过零，匹配点所在区间因交叉方向相反至少有三个不同的零。总数超过 $2n$，矛盾。缩放后取极限可去掉严格性。再将 $q$ 按周期 $A$ 周期化，因 Schwartz 衰减，周期内上确界至多 $1+o(1)$，任一固定点的函数及导数收敛，物理带宽仍不超过 $\sigma$。令 $A\to\infty$ 即得所用不等式。

## 2. 非负径向带限核

存在非负实径向 Schwartz 函数 $\phi$，频率支撑在单位球内，及固定 $\sigma_0>1$，使得 $1\le\sigma\le\sigma_0$ 和 $u>0$ 时
$$
 \int_0^u z^{\delta-1}\phi(z)c_\sigma(z)dz\ge c\min(u^\delta,1). \tag{4}
$$
从 $\phi_0(z)=(\sin(z/2)/(z/2))^2$ 开始。它是半径 $1/2$ 球面的均匀特征函数的平方，故三维 Fourier 支撑在单位球内。先取 $\sigma=1$，由于 $c_1$ 只变号一次，只需检验从 0 到无穷的积分严格为正。

在 $[0,\pi]$，$\phi_0(z)\cos z=(2\cos z-1-\cos(2z))/z^2$，前一个余弦取 14 次 Taylor 下界，后一个取 16 次 Taylor 上界。这些余弦上下界可由 $1-\cos z\ge0$ 连续两次积分递推。尾部用 $\phi_0(z)=2(1-\cos z)/z^2$ 和一次分部积分，得
$$
 \begin{aligned}
 \pi^{-\delta}\int_0^\pi z^{\delta-1}\phi_0(z)\cos z\,dz
 &\ge\sum_{j=1}^8\frac{(-1)^j(2\mathbf1_{j\le7}-4^j)\pi^{2j-2}}
 {(2j)!(2j-2+\delta)},\\
 \pi^{-\delta}\int_\pi^\infty z^{\delta-1}\phi_0(z)dz
 &\le \frac{2}{(2-\delta)\pi^2}+\frac{2}{\pi^3}.
 \end{aligned}
$$
两右边之差超过 $1/60$，见 [精确有理复核](check_dilation.py)。取实径向 Schwartz 函数 $\eta$，$\eta(0)=1$，带宽 $1/2$。用 $\phi(z)=\phi_0((1-\epsilon)z)\eta(\epsilon z)^2$，频率支撑仍合规。由支配收敛可固定充分小的 $\epsilon>0$ 和充分接近 1 的 $\sigma_0>1$，保留正余量。零点附近和单次变号给 (4)。

## 3. 内缩和局部权

平移中心到零。下文将 $X$ 无限周期延拓。固定两个充分大的数 $1\ll B\ll L$，依次选取，与 $R$ 无关。先设 $R\ge2L$，令
$$
 w(r)=(L+d(r,0))^{-\delta},\qquad A=\int_{\Omega_R} w(r)X(r)^4dr.
$$
构造普通欧氏空间上的函数
$$
 Y(r)=\int_{1/R}^{1/L} t^{\delta-1}\phi(t r)X((1-t)r)dt .
$$
$Y$ 是 Schwartz 函数。每个被积函数的频率支撑都在半径 $t+(1-t)=1$ 的球内。将 $Y$ 按原环面周期化为 $Y_{\rm per}$，其 Fourier 系数只取 $Y$ 在原格点上的变换值，因此 $P Y_{\rm per}=Y_{\rm per}$。下面证明
$$
 \int_{\Omega_R}X^3Y_{\rm per}\ge c A-C R^{-\delta}\int_{\Omega_R}X^4,\qquad
 \|Y_{\rm per}\|_2^2\le C\int_{\Omega_R} w^2 X^2. \tag{5}
$$

记 $\langle z\rangle=1+|z|$。对任意固定大 $M$，
$$
 \int_{1/R}^{1/L}t^{\delta-1}\langle tr\rangle^{-M}dt
 \le C_M (L+|r|)^{-\delta}\langle r/R\rangle^{-M/2}.\tag{6}
$$
由取出一半衰减再换元即得，其周期和至多 $C w(r)$。此外 $\int w|\nabla X|^4\le C A$，因为带限导数由固定 Schwartz 核给出，且 $w(r)/w(z)\le (1+d(r,z))^\delta$。同样的核取再生符号在单位球等于 1，再用 Hölder 即得 (1) 首步。

先证 (5) 右式。对周期求和和 $t$ 积分一起用 Cauchy，第一因子是 $t^{\delta-1}\phi$ 的质量，至多 $C w(r)$。因此平方范数至多
$$
 C\int_{1/R}^{1/L}t^{\delta-1}\int_{\mathbb R^3}
 w(r)\phi(tr)|X((1-t)r)|^2dr\,dt .
$$
令 $z=(1-t)r$，此时 $w(r)\le w(z)\langle tr\rangle^\delta$，Jacobian 一致有界。用 (6) 再周期求和，得所需估计。

## 4. 内缩测试的正性

取实带宽 1 的 Schwartz 窗 $\psi$，$\int_{\mathbb R^3}\psi^4=1$ 且 $\int_{|u|\le1}\psi(u)^4du>0$。对中心 $p\in\mathbb R^3$，记
$$
 F_p(r)=B^{-3/4}\psi((r-p)/B)X(r).
$$
带宽不超过 $1+1/B$。取 $B$ 足够大使其不超过 $\sigma_0$。定义冻结平移的配对
$$
 I_0=\int_{\mathbb R^3}\int_{1/R}^{1/L} t^{\delta-1}\phi(tp)
     \int_{\mathbb R^3} F_p(r)^3 F_p(r-tp)dr\,dt\,dp .
$$
由 (3)–(4)，给 $\int F_p^4$ 的系数下界可取
$$
 c\mathbf1_{|p|\le8R}(L+|p|)^{-\delta}
 -C R^{-\delta}\langle p/R\rangle^{-6}.
$$
确实，在 $|p|\le8R$ 补入 $t\in[0,1/R]$ 后用 (4)，所补代价至多 $C R^{-\delta}$。更远处直接用 (6)。令 $r=p+B u$，正项只保留 $r\in\Omega_R, |u|\le1$，可得 $c A$。负项用 Schwartz 窗和平移后 $\langle p/R\rangle^{-6}\le\langle r/R\rangle^{-6}\langle u\rangle^6$，按周期求和得至多 $C R^{-\delta}\int_{\Omega_R}X^4$。这里的正常数及误差常数与 $B,L$ 无关。

最后核对冻结误差。展开 $I=\int_{\Omega_R}X^3Y_{\rm per}=\int_{\mathbb R^3}X^3Y$，插入 $\int\psi(u)^4du=1$，写 $r=p+B u$。除共同因子 $t^{\delta-1}\psi(u)^3 X(p+B u)^3$ 外，$I,I_0$ 的被积项分别为
$$
 \begin{aligned}
 &\psi(u)\phi(t(p+B u)) X((1-t)p+(1-t)B u),\\
 &\psi(u-tp/B)\phi(tp) X((1-t)p+B u).
 \end{aligned}
$$
先将 $\phi$ 的自变量换成 $tp$，再换 $X$ 的自变量，最后换 $\psi$。前两次用中值积分，位移为 $tB|u|\le (B/L)|u|$；第三次位移 $t|p|/B$，由 $\phi(tp)$ 吸收 $t|p|$。更明确地，任取固定大 $M$，利用 $\psi(u)^3$ 的快速衰减、$\langle tp\rangle\le\langle t(p+\theta B u)\rangle\langle u\rangle$ 和 Young 后，误差至多
$$
 C_M(B/L+1/B)\int_{1/R}^{1/L}\!t^{\delta-1}
 \int du\,dp\;\langle u\rangle^{-3M}\langle tp\rangle^{-M}
 \int_0^1\!\sum_{z\in\mathcal Z}\big(|X(z)|^4+|\nabla X(z)|^4\big)d\theta\,dt,
$$
其中 $\mathcal Z=\{p+B u,(1-t)p+B u,(1-t)p+(1-t)B u,(1-t)p+(1-\theta t)B u\}$。对每项以 $z$ 替换 $p$，有 $\langle tp\rangle^{-M}\le C_M\langle tz\rangle^{-M}\langle u\rangle^M$。由 (6) 和带权导数界，
$$
 |I-I_0|\le C(B/L+1/B)A .
$$
先选足够大的 $B$，再选足够大的 $L/B$，可吸收进正项。这就证明了 (5)。

## 5. 用真正的尖球力闭合

取 $Y_*=Y_{\rm per}+C_1 R^{-\delta}X$，$C_1$ 固定足够大。由 (5)，$Y_*$ 是保留方向，$\int X^3Y_*\ge c A$，且
$$
 \|Y_*\|_2\le C\left(\int w^2X^2\right)^{1/2}
 \le C A^{1/4}\left(\int w^3\right)^{1/4}
 \le C A^{1/4}R^{(3-3\delta)/4}.
$$
故 $c A\le \langle PX^3,Y_*\rangle\le C R^{3/2}\|PX^3\|_{2,\mathrm{av}} A^{1/4}R^{(3-3\delta)/4}$，即 $A\le C R^{3-\delta}\|PX^3\|_{2,\mathrm{av}}^{4/3}$。$L$ 已固定，权 $w$ 与 $(1+d)^{-\delta}$ 等价。剩余 $60\le R<2L$ 直接用 $\int X^4=\int X PX^3$ 和 Hölder，代价吸收进固定常数。整个证明没有将平滑投影替换到模型，也未对非线性项做物理积分。
