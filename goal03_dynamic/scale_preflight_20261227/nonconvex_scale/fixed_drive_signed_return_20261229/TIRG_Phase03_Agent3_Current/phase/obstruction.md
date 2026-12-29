# 条件角流增量很小仍不足以排除闭合符号饱和

以下为**非 M1** 的逻辑反例。保留光滑加性 $\sqrt2$ 扩散、连续平稳、原三腿的空间平移和反演对称、五帧 $.004$、固定等向高斯读出、每腿精确匹配信噪比。对 A 或 B 均成立。它不否定实际 M1 的临界标度。

设 $L\to\infty$，稀有质量 $r=L^{-2}$。将证明
$$
 H=\Theta(r),\quad I=\Theta(1),\quad
 T_r(D_{\rm mid}^2)+\sum_k T_r(C_k^2)=O(r\log(e/r)),\quad
 T_r(K_{\rm cl})=\Theta(1).
$$
$C_k$ 是 closure.md 第 4 节中实际条件径向与角流增量。即便这些实际有号量都温和，三腿共同相角也可以把匀速角流的符号锁定到一个几乎可辨的分支上。

## 1. 光滑扩散

令 $x\in\mathbb C^3\simeq\mathbb R^6$，$\varphi_b$ 为实协方差 $b^2 I$ 的中心高斯，
$$
 b_L^2=1/(1-r),\quad \rho_L=(1-r)\varphi_{b_L}+r\varphi_L .
$$
每实分量方差严格为 2，仪器加独立标准高斯。取 $d=(1,1,1)$ 对 A，$d=(1,1,2)$ 对 B，皆有 $n\cdot d=0$。令
$$
 P(x)=\prod_{n_k>0}x_k^{n_k}\prod_{n_k<0}\bar x_k^{-n_k},
 \qquad \Omega(x)=\frac{\pi}{2h_{\rm fr}}\zeta(|x|^2)\Im P(x),
$$
其中 $\zeta$ 光滑非负，支撑于 $(1,16)$，在 3 的邻域等于 1。定义
$$
 (v_L(x))_k=i d_k x_k\Omega(x/L),\qquad
 dX=(\nabla\log\rho_L(X)+v_L(X))dt+\sqrt2\,dW.
$$
$v_L$ 为固定光滑紧支向量场的伸缩，Lipschitz 常数与 $L$ 无关。$\Omega$ 在旋转 $x_k\mapsto e^{id_k\alpha}x_k$ 下不变，故 $\operatorname{div}v_L=\operatorname{div}(\rho_L v_L)=0$。分数是 $-x$ 乘两个逆方差的后验凸组合。固定盒系数光滑、至多线性增长，取初态 $\rho_L$ 即得平稳扩散，反序只需 $v_L$ 换号。$\Omega(\bar x)=-\Omega(x)$ 保证反演协变，$P$ 对原平移群不变保证平移协变。混合仅用于定义一个光滑势，没有静态离散开关。

## 2. 匀速轨迹与真实条件流

$\pm v_L$ 的确定性流为 $\Phi_t^\pm(x)_k=\exp(\pm i t d_k\Omega(x/L))x_k$。有限时窗 $[0,T]$ 的实际扩散满足
$$
 \Pr_\pm\left(\sup_t|X_t-\Phi_t^\pm(X_0)|>z\right)\le C e^{-c z^2}.    \tag{1}
$$
证明：Grönwall 给误差上界为常数乘
$\sup_t|W_t|+\int_0^T|\nabla\log\rho_L(X_t)|dt$。静态分数是相应高斯分数的条件均值。两个高斯分数的方差均不超过 1，故 Jensen 给出均匀平方指数矩。再用平稳性、时间 Jensen 及布朗最大尾即得。

每条确定性腿关于中帧共轭反射精确对齐。若确定性中帧为 $z$，实际有噪中帧为 $y$，则 $|u^{\rm mid}(y)-u^{\rm mid}(z)|\,|z|\le4|y-z|$，$z=0$ 时整条确定性腿为零。由 (1)，$D_{\rm mid}(Y)$ 有均匀平方指数尾。

更强地，因 $Y_0=X_0+N_0$，确定性轨迹可用 $\Phi_t^+(Y_0)$ 拟合，最坏偏差 $B=\sup_t|X_t-\Phi_t^+(Y_0)|$ 也有同一尾界。令 $z(t)=E[X_t\mid Y]$，$\alpha_k=d_k\Omega(Y_0/L)$。对真实条件边际 $\sigma_t$，
$$
 |E_{\sigma_t}v_{L,k}-i\alpha_k z_k(t)|\le C E[B\mid Y].
$$
因为 $v_L$ 在整条拟合轨迹上即为 $i\alpha_k$ 乘相应坐标，且 $\alpha_k$ 一致有界。真实桥的 $j_k$ 还有消息项，按 scale/bridge.md 式 (1) 其时间一范不超过 $2\sqrt{T S(Y)}$。又
$|b_\pm|\le |j_\pm-i\alpha_k z_\pm|$，
$\min(r_+,r_-)|\omega_+-\omega_-|\le\sum_\pm|j_\pm-i\alpha_k z_\pm|$。
故 $C_k(Y)\le C(E[B\mid Y]+\sqrt{S(Y)})$，而 $T_r(S)\le r B_r$，$M$ 固定，得到 $T_r(C_k^2)\lesssim r\log(e/r)$。全态径向概率流本身恒为零。

## 3. 五帧幂次缺口

$v_L$ 只在 $|X|>L$ 时非零。初态混合中以 $1-r$ 权重来自小方差高斯，(1) 保证该部分首次到达此半径的联合概率至多 $Ce^{-cL^2}$。以同一布朗运动耦合两臂，在首次到达前两臂相同。故 $H\le\mathrm{TV}(p,q)\le r+Ce^{-cL^2}$。完整路径 Girsanov 给 $I\le T E_{\rho_L}|v_L|^2\le C$，用到固定 $L$ 的 $v_L$ 有界和固定二矩。

取 $x_*=(i,1,1)$，则 $\Omega(x_*)h_{\rm fr}=\pi/2$。第一腿的 $\Phi_{h_{\rm fr}}^+(Lx_*)/L$ 和 $\Phi_{h_{\rm fr}}^-(Lx_*)/L$ 相距 2。比率坐标下两个映射均独立于 $L$ 且连续。取充分小的固定 $\epsilon>0$，事件
$$
 E=\{|Y_0/L-x_*|<\epsilon,\quad
 |Y_{h_{\rm fr}}/L-\Phi_{h_{\rm fr}}^+(Lx_*)/L|<1/2\}
$$
在正臂概率至少 $c r$。宽高斯初值落入充分小邻域有固定正条件概率，再用 (1) 与仪器噪声尾。反臂中若 $X_0/L$ 落在 $2\epsilon$ 邻域，第二条件要求阶 $L$ 的偏差，否则第一条件就要求阶 $L$ 的读出噪声。因此 $q(E)\le C e^{-cL^2}$。

用二值数据处理，$I\ge p(E)\log(1/q(E))-\mathfrak h(p(E))$，$\mathfrak h$ 为二元熵，$p(E)=O(r)$ 由初帧尾得到。故 $I\gtrsim1$。在 $E$ 上对方向后验作 Cauchy 得 $H\ge(p(E)-q(E))^2/[2(p(E)+q(E))]\gtrsim r$。结合 closure.md 式 (1)、(4) 及 $H\asymp r$，$T_r(K_{\rm cl})\asymp 1$ 即得。事实上 $T_H(A_+)/I\to1$ 且 $T_H(K_{\rm cl})/I\to1$，在式 (4) 取 $\epsilon$ 适当趋零即可。

故仅凭平移反演、光滑椭圆扩散、同信噪和小的镜像角流增量，不能删除原三腿的闭合分支检验。要在 M1 封闭它，必须使用实际动力学或电影分布的额外结构。
