# 第二深点也成立的整块大体积界

沿用[低频反馈的局部测试](../analysis/PATCH_ZH.md)的全部真实 M1 参数和记号，$B$ 为零模加第一壳，也可为任意固定整数频标的非空实块。设 $s^2=E\|x-Ex\|^2,\; p^2=E\|E[x-Ex\mid Y]\|^2$，$Y$ 为删去整块后的单帧，$P_*=Vp^2=P_B^{\rm snap},\ \chi_B=Vs^2$。以下不使用割线衰减，对 $\beta=-\tau=.15625,.234$ 及整个 $[0,.234]$ 统一成立。

**定理。** 对充分大盒，
$$
 \boxed{\qquad
 \Delta_B\le C\chi_B\le
 \frac{C' V}{\sqrt{\log(2+V/(1+P_*))}} .
 \qquad}                                                           \tag{1}
$$
因此仅给一帧时的可预测方差一旦次广延，整块总方差和方向增量就同时次广延。反过来，若 $\chi_B\ge\epsilon V$，则 $P_*\ge c_\epsilon V$，其中 $c_\epsilon$ 可取 $c\exp(-C/\epsilon^2)$。特别地，取 $\beta=.234$ 且删掉全部七个实坐标，(1) 仍成立。它不决定 $P_*$ 是否次广延，也不排除连续临界发散。

## 1. 让局部热位移随体积增大

取 $M$ 充分大且 $M^4\le c_0\log V$，稍后选固定小 $c_0$。所有大写 $C$ 均与 $V,M$ 无关，可依行改变。沿用上引第 2 节的卷积 $T$、$Z(r)=-(TY)(r)$、热环位移 $w_r$ 和宏观分格 $C_i$。给定任意初态运行两单位真实时间。将终态平移 $-B_M w_r$，$B_M=c_1 M$，$c_1$ 足够大。用末时段长度 $\delta=M^{-2}$ 上从零开始的线性位移，得平移终律相对于原终律的熵 $\mathcal H_r$ 满足
$$
 \int \mathcal H_r\,dr \le
 C\left[M^2/\delta+\delta(M^2+M^4+M^6)\right]\le C M^4 .             \tag{2}
$$
确实，原路径加上给定平移路径的额外漂移是平移速度减原漂移差。速度平方积分乘 $V$ 至多 $C M^2/\delta$。线性差、二次主动差与三次差逐项用 $L^2$ 投影收缩，按 $r$ 平均的平方代价乘 $V$ 至多
$C(M^2+M^4+M^6)(1+E\int X^4)$。这里用 $\int |w_r(z)|^j dr\le C_j/V$ 对 $j\ge2$ 成立，导数同样成立，及正时间统一四矩。熵不等式可如[热环平移式 (4)](../../collective_0101/analysis/OBSERVER_ZH.md)由 Brownian 控制得到，先停在控制能量阈值，去停时用终律相对熵的下半连续性。

保持小的例外格比例 $\rho$ 固定。由 (2) 和 $\int E Z^2\le C$，去掉比例 $\rho/2$ 的位置后，平移后的 $Z\ge2M+1$ 概率至少 $1/2$，平移熵不超过 $C M^4$。二点熵界说明原律下该事件概率至少 $e^{-C M^4}$。这些位置在至少 $1-\rho$ 比例的格中占一半以上。对从 $2M$ 至 $2M+1$ 的截断斜坡取格内平均，其 Lipschitz 常数至多 $C|C_i|^{-1/2}$。故除概率至多
$$
 C N_{\rm cell}\exp(-c V N_{\rm cell}^{-1}e^{-C M^4})               \tag{3}
$$
的事件外，至少 $1-\rho$ 比例的格有
$\int_i{\bf1}_{Z\ge2M}\ge e^{-C_2 M^4}$。这里 $N_{\rm cell}$ 是等体积格数，$\int_i$ 是格内概率平均。该结论按原稳态初值混合仍成立。无需任意两个格的独立性。

## 2. 代价增长和测试的正号

在[局部测试式 (4)](../analysis/PATCH_ZH.md)取同一 $\phi_M$ 和
$l=C_3 M^5$，其中 $C_3>6(C_2+1)$。每个好格的指数权 $\omega_i$ 在 $Z\ge3M/2$ 上的质量至少 $1/2$，因为 $l(\phi_M(2M)-\phi_M(3M/2))=C_3 M^4/6$。全格 $\omega_i\le\exp(C_3 M^4)$。取每轴格数 $\lceil e^{C_4 M^4}\rceil$，其中 $C_4>C_3+1$。于是 $N_{\rm cell}\le e^{C M^4}$。选固定 $c_0$ 足够小，(3) 至多 $e^{-V^{1/2}}$。

沿用该文的向量 $g(Y)$。有 $\|g\|\le C/M$。令 $W=Hb(X)-Hb(Ex+Y)$，$H=P-L$，$y=x-Ex$。在 $Q=\int X^4\le K_0$ 及上述好格事件上，
$$
                     \langle y,\partial g[W]\rangle\ge c\|y\|^2 .    \tag{4}
$$
说明常数的统一性。局部测试第 3 节中先换卷积内的 $y$，再换成格心值，两项误差合计至多
$$
 C e^{C_3 M^4}(R^{-1}+e^{-C_4 M^4})\|y\|^2 .
$$
因为每格是概率平均、外层有 $|C_i|$，仅需指数权的上界。扣低模的误差至多 $C M^{-2}\|y\|^2$，只用权在每格归一。主项在每个好格至少 $|C_i|y(r_i)^2/24$，在其余格非负。先固定小 $\rho$，再取 $M$ 的下限充分大并缩小 $c_0$，即得 (4)。

对任意场有
$$
 \|\partial g\|+\|\mathcal L_m g\|\le C e^{C M^4}(1+Q)^C .
$$
这里 $\mathcal L_m$ 对 $Y$ 取 $Hb(Ex+Y)$ 和原扩散。一次导数按格加权求和的代表向量上确界至多 $C e^{C_3 M^4}$，与三次漂移配对只需空间三矩。二阶导数含 $\phi_M''$ 和 $l$ 乘一次导数的格内协方差，沿单位方向的二阶型至多 $C(1+l)e^{C_3 M^4}$。乘 $D$ 求迹时 $D\,\mathrm{rank}(P)$ 有界。这些估计也给 (4) 例外事件对期望的贡献至多 $C e^{-c\sqrt V}$，利用 $Q$ 的固定阶矩和指数尾。

## 3. 求解

直接测试 $\langle y,g(Y)\rangle$。两组 Brownian 正交，稳态给
$$
 E\langle y,\partial g[W]\rangle
 =-E\langle Lb,g\rangle-E\langle E[y\mid Y],\mathcal L_m g\rangle .
$$
由[漂移二矩估计](../gradient/GAMMA_ZH.md)及 (4)，
$$
 s^2\le C(s+\sqrt p)/M+C e^{C M^4}p+C e^{-c\sqrt V}
 \le s^2/2 + C/M^2 + C e^{C M^4}p+C e^{-c\sqrt V}.
$$
取 $A=2+V/(1+P_*)$。$A$ 足够大时选 $M^4=c_5\log A$，固定 $c_5$ 同时使 $M^4\le c_0\log V$ 且 $e^{C M^4}\le A^{1/4}$。因 $p\le(A-2)^{-1/2}$，右端吸收后 $s^2\le C/\sqrt{\log A}$。$A$ 小于这个固定阈值时用一致二矩即可。最后按[原始双帧定理](../../collective_0101/analysis/RAW_ZH.md)及热下界得到 (1)。
