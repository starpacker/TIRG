# 不含谱隙常数的全时域有限矩证书

**只用原生成元及有限阶稳态矩，就能同时外包全部时滞的脉冲响应、自协方差和完整功率谱的积分误差。** 每个固定盒的误差可随试探阶数趋零。证书不需要输入条件密度、得分、真实时钟或 Poincaré 常数。未证明阶数可与盒长无关，也未给出原大盒的实际数值区间。

原 M1、零外场、原球和固定驱动。沿用[主线 R116](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md)的真实生成元 $L$ 和[静态矩证书](../joint/MOMENTS_ZH.md)的 $M[p]=E_\mu p$。记 $D=1/V$，$P_t$ 是真实半群。以下任意给定观测 $p$ 及向量扰动 $B$ 为原保留场的多项式。典型选择为 $p=q,\ B=e_0$ 或 $P|\nabla X|^2$。

## 1　只需有限张矩表的全时域误差

定义真实脉冲梯度和响应
$$
 u(t)=\partial_X P_t p,\qquad Y_B(t)=E_\mu\langle B,u(t)\rangle .
$$
给定任意正数 $\sigma,a_0$ 和多项式 $p_0,\ldots,p_n$，试探
$$
 H(t,X)=e^{-\sigma t}\sum_{i=0}^n t^i p_i(X),\qquad
 \widetilde u(t)=\partial_X H(t),\quad
 r=(\partial_t-L)H=e^{-\sigma t}\sum_i t^i r_i,
 \qquad r_i=(i+1)p_{i+1}-(\sigma+L)p_i ,
$$
其中 $p_{n+1}=0$。对任意标量 $b,b_i$ 取
$$
 \begin{aligned}
 I_m&=m!/(2\sigma)^{m+1},\quad
 G_{ij}=a_0 I_{i+j}+2I_{i+j+1}+I_{i+j+2}/a_0,\\
 E_0&=M[(p-p_0-b)^2],\qquad
 E_1=\sum_{ij}G_{ij}M[(r_i-b_i)(r_j-b_j)],\\
 \Delta&=\sqrt{V/2}\,(\sqrt{E_0}+\sqrt{E_1}).
 \end{aligned}                                                  \tag{1}
$$
则
$$
 \boxed{\quad
 \|u-\widetilde u\|_{L^2(\mathbb R_+\times\mu)}\le\Delta,\qquad
 \|Y_B-M[\langle B,\widetilde u\rangle]\|_{L^2(\mathbb R_+)}
 \le\sqrt{M[\|B\|^2]}\,\Delta .
 \quad}                                                         \tag{2}
$$
符号 $a_0$ 仅为时间权的参数，不改变原驱动。$E_0,E_1$ 均为有限矩的线性组合。固定试探后可分别通过静态矩规划上包。脚本 [check_time_poly.py](check_time_poly.py) 提供有理时间 Gram、残差系数与实折扣变换函数。

证明用真实稳态平方恒等式
$$
 \int_0^\infty E\|\partial P_t g\|^2dt=V\,{\rm Var}_\mu(g)/2
 \le (V/2) M[(g-c)^2]                                         \tag{3}
$$
对任意固定 c。等号由固定盒遍历及 $L^2$ 收敛，有限时间上界仅用收缩。Duhamel 等式给
$$
 u(t)-\widetilde u(t)=\partial P_t(p-p_0)
 -\int_0^t\partial P_{t-s}r(s)\,ds .
$$
每个 s 对后项在 $t\ge s$ 上用 (3)，再用 Minkowski。这时只需支付 $\int_0^\infty\|r(s)-e^{-\sigma s}\sum_i b_i s^i\|_{L^2(\mu)}ds$。取 $w(s)=a_0(1+s/a_0)^2$，有 $\int_0^\infty w^{-1}=1$，Cauchy 给该积分至多 $\sqrt{E_1}$，即得 (2)。

## 2　逐滞后、任意滤波、完整谱和联合符号

**逐滞后。** 用 $(Lp,\partial_t H)$ 替换 $(p,H)$，再次计算 (1)，得 $\Delta_1$。第二次残差就是 $\partial_t r$。由 $\dot u=\partial_X P_t Lp$ 和 Hilbert 空间的一维平方分部，
$$
 \sup_{t\ge0}\|u(t)-\widetilde u(t)\|_{L^2(\mu)}
 \le\sqrt{2\Delta\Delta_1}.
$$
只需沿某列 $t\to\infty$ 末端二范数趋零，已由 (2) 保证。响应的逐时误差再乘 $\sqrt{M[\|B\|^2]}$。从而在给定盒上可以同时核对整个时间区间，避免把若干离散时点当作连续窗的上界。

**滤波。** 对任意 $h\in L^2(\mathbb R_+)$，在 (2) 右端再乘 $\|h\|_2$ 即给 $\int h Y_B$ 的误差。长度 T 的阶跃取 $\sqrt T$，$\lambda>0$ 的指数折扣取 $1/\sqrt{2\lambda}$，任意附加实频率的复相位不增加误差。试探的复折扣变换直接为 $\sum_i i!(\sigma+\lambda+i_{\rm im}\omega)^{-i-1}M[\langle B,\partial p_i\rangle]$，$i_{\rm im}=\sqrt{-1}$。对任意线性组合 $B$ 可先合并再平方。两个通道 $B,C$ 的脉冲内积误差至多
$$
 \sqrt{M[\|B\|^2]M[\|C\|^2]}\, \Delta(2U+\Delta),
 \qquad U=\sqrt{V{\rm Var}_\mu(p)/2}.
$$
也适用于内积中乘任意模长至多 1 的时间权。可与[动态符号证书](DYNAMIC_ZH.md)和[未来预测约束](FORECAST_ZH.md)交叉核验。

**协方差及谱。** 对实 p，令 $C_p(t)={\rm Cov}_\mu(p(X_0),p(X_t))$。有真实非可逆恒等式
$$
 C_p(t)=2D\int_0^\infty E\langle u(s),u(s+|t|)\rangle ds,\qquad
 S_p(\omega)=2D E\|\widehat u(\omega)\|^2.                      \tag{4}
$$
第一式取 $t\ge0$，对 $E[(P_s p)(P_{s+t}p)]$ 在 s 上求导，稳态乘积公式给导数 $-2D E\langle u(s),u(s+t)\rangle$，固定盒末端为 $(E p)^2$。第二式用时间零延拓和 Fourier 变换，固定盒可用指数衰减，亦可先按 Plancherel 得到谱密度。两式不要求详细平衡。令 $\widetilde C,\widetilde S$ 为右边换成 $\widetilde u$ 后的显式函数。由半轴平移收缩和 Plancherel，
$$
 \boxed{\quad
 \max\left\{\sup_{t\in\mathbb R}|C_p(t)-\widetilde C(t)|,\
   \int_\mathbb R |S_p(\omega)-\widetilde S(\omega)|\frac{d\omega}{2\pi}\right\}
 \le 2D\Delta(2U+\Delta).
 \quad}                                                         \tag{5}
$$
$\widetilde C$ 是 $|t|$ 的指数乘多项式，$\widetilde S$ 是有理函数。式 (5) 包含任意频带谱质量的误差，不能将 $L^1$ 谱证书当成尖峰点值或静态积分响应的无条件误差。点值 $\omega=0$ 可另用[固定盒有谱隙的证书](../joint/MOMENTS_ZH.md)。

## 3　为何在每个固定盒误差都能收缩到零

下面证明固定任一 $\sigma,a_0>0$，可以同时使 $\Delta,\Delta_1$ 任意小。只依靠存在某个固定盒收敛速率，不在误差公式中引入该速率。

先将 $p$ 去掉均值。$P_t p$ 的前两阶时间导数为 $P_t L^j p$，$j=1,2$。每个 $L^j p$ 仍为多项式，$j\ge1$ 时均值为零。固定盒上 $P_t p$ 及上述导数在 $L^2(\mu)$ 以某个正速率衰减。用从 T 到 $T+1$ 平滑下降到零的时间截断 $\eta_T$，拟合目标先取 $H_*=\eta_T P_t p$。其残差 $\eta_T' P_t p$ 和残差导数的 $L^2(w\,dt\,d\mu)$ 范数趋零。在 t 为零处初值及初值的一阶时间导数均精确。

令 $D(L)$ 取图范数 $\|f\|_2+\|Lf\|_2$。$H_*$ 连同全部有限阶时间导数均是 $D(L)$ 值连续函数，具有紧时间支撑。给定 $\gamma>0$，定义右侧积分
$$
 (K_\gamma v)(t)=\int_t^\infty e^{-\gamma(s-t)}v(s)ds.
$$
它在 $L^2(w\,dt;D(L))$ 上有界，因为 $w$ 非减，向右平移收缩，且 $(K_\gamma v)'=\gamma K_\gamma v-v$。零点取值也由 Cauchy 控制。令 $W_*=(\gamma-\partial_t)^2 H_*$，则 $H_*=K_\gamma^2 W_*$。

函数 $e^{-\sigma t}$ 乘时间多项式在 $L^2(w\,dt)$ 中稠密。若标量函数正交于所有这些函数，则其乘 w 后的 Laplace 变换在 $\Re z>0$ 解析，在 $\sigma$ 处全部导数为零，故由变换唯一性原函数为零。图范数值的情形先用有限秩逼近。所需空间系数在图范数下可取多项式。具体地，$W_*$ 的连续图范数取值由 $P_t L^j p$ 的有限组合构成，每个固定 t 下可先作光滑空间截断，再对紧支撑光滑函数作 Fourier 和 Taylor 逼近，见[静态矩证明](../joint/MOMENTS_ZH.md)第 3 节。对这里的多项式初值，固定 t 时 $P_t L^j p$ 及其一阶空间导数至多多项式增长。前者来自径向矩，后者用有限时间共同度量的切向上界。其生成元像 $P_t L^{j+1}p$ 同样受控，故上述截断的误差在图范数下消失。

于是可在 $L^2(w\,dt;D(L))$ 中用指数乘时空多项式逼近 $W_*$。施加 $K_\gamma^2$ 后仍是同一指数乘时空多项式，函数本身和前两阶时间导数均在该空间收敛，零点处函数和一阶导数在图范数下也收敛。故 (1) 的两个残差和初始误差同时趋零。原 p 的常数项在第一份初值误差中由 b 吸收，$Lp$ 不需改动。选择足够高的静态矩层级即可将所有固定试探使用的矩收紧到相同精度。该论证为存在性及可逐项复核的上界，未给固定体积的一致低阶次数。

## 4　完全有限的实际复算方式

给定 H 及其时间导数，只须把 (1) 中的全部项在同一个 M 上展开，按[静态矩规划](../joint/MOMENTS_ZH.md)的 M 部分上包。$E_1$ 是正权平方的完整多项式，不能把各交叉项的试探值当作已知。响应、协方差和谱近似本身的系数也来自 M，必须同时外包。有限个系数区间可用时间或频率基函数对应的范数及三角不等式传播。对 $\widetilde S$ 的有理基，$|\sigma+i_{\rm im}\omega|^{-i-j-2}$ 可积，因而系数区间收缩会给出积分误差收缩。对有理参数和场代数系数应保留精确代数数或定向外包。

算法检查只用 python3 -B joint_ward/check_time_poly.py，检查符号、时间 Gram 和导数恒等式。没有求解原大盒矩规划，不将抽象代数核验当成实际三维数值认证。没有新增物理积分或访问确认集。
