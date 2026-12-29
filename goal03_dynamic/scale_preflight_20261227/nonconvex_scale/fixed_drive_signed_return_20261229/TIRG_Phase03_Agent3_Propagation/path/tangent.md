# 真梯度张量的一、二阶主动误差

承接 [017cd6a](https://github.com/starpacker/TIRG/commit/017cd6abe89221871665a63ad76fa0f87898f971) 的 fn_field_R3_A_r1_peano、tirg_actual_A_tensor_actual_budget 和 tirg_actual_charge_Lp_a_posteriori。这里固定 $\omega=50$。$h=.004$，四个正时距都保留。以下均用原 Gibbs $\mu$，$A=-L_0$，$A_g=A-gB$，$D=\nabla$。$P_t=e^{-tA}$，$W=AI+\nabla^2 U$ 为一形式算子。

协作包最后一个误差公式的难点在于，主动变分的源看似需要估计未知误差的空间导数。用梯度的特殊结构，**可以只输入试探及其显式残差，按一次标量平滑估计递推到二阶**。

## 1. 递推估计

对 $X=F,G,C_gF,C_gG$ 的任一臂，$C_g$ 为协作包的 Peano 乘子。写
$Y_j(t)=[g^j]D e^{-tA_g} X(g)$，$j=0,1,2$。任给具有正确总荷的近似 $y_j(t)$，置 $y_{-1}=Y_{-1}=0$。计算
$$
 R_j=(\partial_t+W)y_j-D(V\cdot y_{j-1}),\quad
 E_j=Y_j-y_j,\quad (\partial_t+W)E_j=D(V\cdot E_{j-1})-R_j .
$$
精确式来自对标量方程求导。对近似无须假定 $y_j$ 为梯度，但必须按上式求残差，不能对非梯度近似把 Jacobian 转置掉。

取 $p_0=6,p_1=3,p_2=2$，记 $H_p=L^2(dt;L^p(\mu))$，可在有限区间或正半轴使用。对总荷 $\pm c$ 的任一奇偶扇区，标量与一形式的谱下界均可取 29。确实按前包梯度递推，一条腿即结束至少需 $1+9|c|^2=46$，至少两条腿付 $9\|c\|_1+2=29$。用协作包对 $|Y|^{p/2-1}Y$ 的能量估计，
$$
 \|e^{-tW}\|_{p\to p}\le e^{-\kappa_p t},\qquad
 \kappa_p=1+28\cdot4(p-1)/p^2 .
$$
不取绝对值消掉电荷。接着对同荷标量 $b$ 使用
$$
 \|DP_t b\|_p\le (e^{2t}-1)^{-1/2}\|b\|_p,\qquad p\ge2 .
$$
证明为 $P_t|b|^2-|P_tb|^2=2\int_0^t P_r|DP_{t-r}b|^2dr$，被动曲率下界 1 使被积量至少为 $e^{2r}|DP_t b|^2$，再用 $L^{p/2}$ 收缩。

把最后 $\ell=\min(t,1/(2\kappa_p))$ 的平滑时间与其余一形式收缩组合，$DP_t$ 的 $p\to p$ 范数以
$k_p(t)=e^{-\kappa_p(t-\ell)}/\sqrt{2\ell}$ 为上界，$\int_0^\infty k_p=2/\sqrt{\kappa_p}$。由 $e^{-tW}D=DP_t$ 和时间卷积 Young 不等式，得到
$$
 \boxed{\|E_j\|_{H_{p_j}}\le
 \frac{\|E_j(0)\|_{p_j}}{\sqrt{2\kappa_{p_j}}}
 +\frac{\|R_j\|_{H_{p_j}}}{\kappa_{p_j}}
 +a_j\|E_{j-1}\|_{H_{p_{j-1}}}.}
$$
$j=0$ 省最后一项。$a_1=2\|V\|_6/\sqrt{\kappa_3}<74.154$。对 $j=2$ 有更紧的 $a_2=\|V\|_6/\sqrt{29}<35.032$。证明为对 $b(t)=V\cdot E_1(t)$ 作被动谱分解，每个 $\lambda\ge29$ 上的卷积核为 $\sqrt\lambda e^{-\lambda t}$，时间一范至多 $1/\sqrt{29}$。按 $D^*D=A$ 正交平方求和，最后用空间 Hölder。两个上界都使用 tangent.py 的 $\|V\|_6<188.651$。积分换序可先对光滑源及有限时间做，再由有界映射延拓。

若 $E_0(0)=E_1(0)=E_2(0)=0$，合并滤波初值还可以**保留有号时间差**。设 $\mathbb S(t)$ 是上述三角系统去掉 $R$ 的演化，$c_n=w_n e^{\omega nh}/h^2$。则
$$
 \sum_{n=1}^4 c_n E(nh)
 =-\int_0^{4h}\mathbb S(t)
     \left[\sum_{n:nh\ge t}c_n R(nh-t)\right]dt .
$$
每个分量先在中括号中合并。为估其第 $j$ 分量的 $p_j$ 范数，可把第 $i\le j$ 路合并源的 $p_i$ 范数乘
$e^{-\kappa_{p_i}\cdot} * (\|V\|_6 k_{p_{i+1}})*\dots*(\|V\|_6 k_{p_j})$
在 $t$ 的值并积分。这里是定时点费用，最后一级仍用完整 $k_2$，不可套用前面仅针对平方时间积分的折半常数。$A_g^2$ 和原点的多项式项可在初值直接精确纳入。

## 2. 从时间误差到四时距测试

协作恒等式给
$$
 N(g)=2\Re\int_0^\infty
 \left[\Gamma(P_t^gF,P_t^g C_gG)-\Gamma(P_t^gG,P_t^g C_gF)\right]dt,\quad
 \mathcal R=\mu N_2+\mu(sN_1)+\mu(\nu N_0).
$$
令 $\widehat N$ 为试探代入所得。对各正负臂和 $i+j=k$，把
$$
 2\big(\|E_i\|\|y'_j\|+\|y_i\|\|E'_j\|+\|E_i\|\|E'_j\|\big)
$$
求和，撇号指另一臂，各范数使用本阶的 $H_p$。这就分别上包了 $N_k-\widehat N_k$ 的 $L^2,L^2,L^1$ 范数，因为空间倒指数之和对 $k=0,1$ 不超过 $1/2$，$k=2$ 不超过 1，时间用 Cauchy。可把试探对参考张量的已知有号差单独精算。

三个参考输入取自同一提交的 $\omega=50$ 精确证书，$N_{0\gamma}=0,\ \mathrm{sd}_\gamma N_{1\gamma}<.007119181$，
$K_\gamma=N_{2\gamma}+p N_{1\gamma}$ 满足
$\gamma K_\gamma>-.000047143,\ \mathrm{sd}_\gamma K_\gamma<.070152$。密度改进给
$$
 \mu(N_{2\gamma}+sN_{1\gamma})>
 -.000047143-\sqrt{.09441}\cdot.070152
 -\sqrt{9.526}\cdot2.256\cdot.007119181>-.072 .
$$
令 $\Delta_j=N_j-N_{j\gamma}$。由新曲率与本包总二阶密度界，以下为一个**充分条件**：
$$
 \mu|\Delta_2|\le .50,\quad
 \operatorname{sd}_\mu \Delta_1\le .040,\quad
 \operatorname{sd}_\mu \Delta_0\le .00055 .
$$
按内部未截数值，最坏损失小于 $1.95334$，若成立则
$\max_{1\le n\le4}|f(nh)|>10^{-8}$。这由前包式 (5) 的加权和及 tangent.py 的有理指数上端得到。当前尚未构造使三个实际误差同时达标的臂，因而没有使用这个条件下界作为物理结论。其他平移率必须重算所有参考输入。


## 3. 无需二阶臂的直接单时距版本

[337efad](https://github.com/starpacker/TIRG/commit/337efadb1d3ce4e2d1aeb10b01dbb9922ad1febe) 的 tirg_actual_A_scalar_current_direct 进一步在梯度上消掉 Sylvester 逆。按该文
$$
 f(h)/2=\Re\mu[j_2\cdot\Psi_0+j_1\cdot\Psi_1],\quad
 j_2=\mathcal P_{\rm sol}(sV),\quad j_1=\mathcal P_{\rm sol}V,\quad
 \Psi_j=\sum_{i+l=j}\int_0^h X_i(h-t)Y_l(t)dt,
$$
$X_i=[g^i]P_t^g F$ 为标量，$Y_l=[g^l]D P_t^gG$ 为一形式。

这里可以给更便宜的一阶主动费用。取两臂的**标量**试探 $x_i,y_i$，令 $r_i=(\partial_t+A)x_i-V\cdot Dx_{i-1}$，$q_i$ 对 $y$ 同样定义。初值匹配。用 $\mathcal H_p=L^2([0,h],dt;L^p(\mu))$，$h=.004$，积分核 $1/\sqrt{2t}$ 在 $[0,h]$ 上一范为 $\sqrt{2h}$。由第 1 节的标量平滑及 Markov 收缩直接得到
$$
\begin{aligned}
 \|X_0-x_0\|_{\mathcal H_6}&\le h\|r_0\|_{\mathcal H_6},\\
 \|X_1-x_1\|_{\mathcal H_3}&\le h(\|r_1\|_{\mathcal H_3}+16.88\|r_0\|_{\mathcal H_6}),\\
 \|Y_0-Dy_0\|_{\mathcal H_6}&\le\sqrt{2h}\|q_0\|_{\mathcal H_6},\\
 \|Y_1-Dy_1\|_{\mathcal H_3}&\le\sqrt{2h}(\|q_1\|_{\mathcal H_3}+16.88\|q_0\|_{\mathcal H_6}).
\end{aligned}
$$
用到 $\sqrt{2h}\|V\|_6<16.88$。例如标量主动误差由 $-r_1+V\cdot D(X_0-x_0)$ 驱动，后者用 $L^6\times L^6\to L^3$，再由标量平滑控制。无需给未知前阶误差另设空间导数假设。第 2 节的乘积费用去掉系数 2，按 $i+l=j$ 相加，即给出 $\|\Psi_j-\widehat\Psi_j\|_2$。若一侧标量误差更小，可以交换两侧做整项，因 $j_1,j_2$ 均无散。此时需同时改变符号。

这份直接检验与第 2 节的 Peano 检验互相独立。若 $L^6$ 高阶 Wick 范数太大，不能用比较高斯的二范直接替代。协作包 fn_history_R3_A_r0_peano 的 SECOND_TENSOR_REPORT_ZH.md 已见低阶残差超出其预算，单纯补入二次被动 Fréchet 项并未给出其合格试探。
