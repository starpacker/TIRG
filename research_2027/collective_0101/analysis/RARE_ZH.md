# 临界慢谱的稀有事件检验

[删块估计](ERASE_ZH.md)的全谱二范数版本用了相对四矩界。这可能漏过几乎所有方差都由极罕见波动产生的情形。下面直接处理**任意收缩的物理频带**，不限制四矩比，不假定标准化振幅有非退化极限，也不假定瞬时峰的方差全是慢的。

**核心结果。** 如果删去一组长波后，遗漏项仍在收缩频带内承担峰值量级的谱质量，那么只需改变一次初态的抽取概率、随后保留全部原始独立热噪声，就能构造一个在每个固定时间上渐近平稳的系综。它的初态相对熵至多为对数阶，且在局部热力学极限，原场或平方场有不消失的零波数分量（相对于原稳态均值）。可用任意大但固定的空间窗口检验这项差异。若普通稳态极限没有此分量，两种极限律必定不同。

## 1. 有限盒中的二选一

沿用[原方程和记号](ERASE_ZH.md)。$B_R$ 包含零、共轭闭合，$|B_R|\le n$ 先固定，$\max_{k\in B_R}|k|\to0$。可取零和前任意固定个壳。取 $s^2\ge\max_{j\in B_R}c_j$，$Vs^2\to\infty$，例如取全部频点的最大方差，或只取块内峰值。置
$$
 Z=\|X\|^2,\quad Q=\int X^4,\quad
 A^2=\sum_{p\in B_R-B_R}\big(|u_p|^2+|(X^2)_p-z{\bf1}_{p=0}|^2\big),
 \qquad U_B^2=\sum_{j\in B_R}|u_j|^2 .
$$
场的带外系数补零。以下各期望均使用真实稳态，除非专门写出其他初态。$M_v$ 表示中心化时间自谱，总质量等于方差，频率按 $e^{it\omega}$。写 $r_k=R_k^c$ 为[路径恒等式 (3)](ERASE_ZH.md)的中心化余量，$J_k$ 为该文只读块外场的预测。

假设沿某子列有常数 $\epsilon>0$、$k\in B_R$、任意实中心频率 $\omega_R$、宽度参数 $h_R\downarrow0$ 满足
$$
 M_{r_k}([\omega_R-h_R,\omega_R+h_R])\ge\epsilon s^2.             \tag{1}
$$
则存在空间平移不变的初态 $\nu_R\ll\mu_R$，满足
$$
 \boxed{\quad E_{\nu_R}A^2\ge c_{n,\epsilon}>0,\qquad
   \left\|\frac{d\nu_R}{d\mu_R}\right\|_\infty\le C_{n,\epsilon}/s^2,
 \qquad \|\nu_R P_t-\nu_R\|_{\rm TV}\le 2\min(1,t/T_R).\quad}      \tag{2}
$$
可取 $T_R=\min(h_R^{-1},\log(Vs^2))$，大盒中趋于无穷。这里 $P_t$ 为原 M1 真半群。特别地相对熵至多 $\log(C_{n,\epsilon}/s^2)=O(\log V)$。若 $\mu_R$ 自己已有 $E_{\mu_R}A^2$ 不趋零，可以直接取原稳态的相应子列。式 (2) 的内容主要在原稳态没有宏观调制时。

### 证明

逐项看 $R_k$，在 $Z\le23$ 上
$$
 |R_k|\le C_n U_B A .                                               \tag{3}
$$
平方场调制用差频，主动交叉项的梯度杀掉常数，$Xx^2,x^3,|\nabla x|^2$ 用 $U_B\le A$ 和 $\|X\|\le\sqrt{23}$。在全空间 $|R_k|\le C_n(1+Z)^{3/2}$。由原稳态径向指数尾和 $EU_B^2\le ns^2$ 得 $\|r_k\|_2\le C_n s$。对 $R_k$ 作固定光滑截断，取 $v=\psi(Z) R_k-E_\mu[\psi(Z)R_k]$，$\psi=1$ 于 $[0,22]$，在 $[23,\infty)$ 为零。于是
$$
 \|v-r_k\|_2\le C_n e^{-cV},\qquad
 \|v\|_\infty+\sup_X\|\partial_X v\|\le C_n .
$$
导数界直接由有限个 Fourier 系数、平方系数导数 $\le2\|X\|$ 和物理乘子有界得到。复值导数按两个实分量计。

取 $T=T_R$，沿真路径及从初态作预测分别定义
$$
 L=\frac1T\int_0^T e^{-i\omega_R t}v(X_t)\,dt,\qquad
 l(X_0)=E[L\mid X_0],\qquad d=E|l|^2 .
$$
因 $h_RT\le1$，该窗在 (1) 内的功率传递至少为 $(\sin(.5)/.5)^2$。截断只改变指数小的二范数。故 $E|L|^2\ge c\epsilon s^2$。对每一时刻用[独立热浴等式 (1)](MEMORY_ZH.md)和流导数界，再对窗口平均用 Jensen，得
$$
 E|L-l|^2\le C_n D T e^{.468T}=o(s^2).
$$
最后一步用 $T\le\log(Vs^2)$。因此 $c\epsilon s^2\le d\le C_n s^2$，且 $El=0$。取
$$
 d\lambda=|l|^2\,d\mu/d,\qquad
 \nu_R=\frac1T\int_0^T \lambda P_t\,dt .                            \tag{4}
$$
$l$ 在空间平移下只乘以同一相位，故两者均平移不变。$\lambda$ 的密度由一致上界和 $d$ 的下界控制，同一界由不变性传至 $\nu_R$。时间平移只影响两端，总变差界立即得到。这是**初态抽样**的混合，选定初态以后的所有噪声均与初态独立，未按未来样本筛选。

最后，由 $E\bar l L=d$，减均值项因 $El=0$ 精确消去。对时间和路径一起使用 (3) 及 Cauchy，
$$
 d\le C_n\left(\frac1T\int_0^T E[|l(X_0)|^2 A(X_t)^2]\,dt\right)^{1/2}
               \left(E_\mu U_B^2\right)^{1/2}
    \le C_n \sqrt{d E_{\nu_R}A^2}\ s .
$$
这证明 (2)。还可见 $\mu_R(A>c_1)\ge c_2 s^2$，其中 $c_1,c_2>0$ 与盒长无关。因为 $Z\le22$ 时 $A$ 一致有界，补集在 $\nu_R$ 下贡献指数小，故该事件在 $\nu_R$ 下概率离零，再用密度上界。整个构造只用真稳态的普通矩，不需要控制被放大的四矩比。

## 2. 通过原热浴的平稳局部极限

取子列使 $\beta_R,m_R,z_R$ 收敛至 $\beta_*,m_*,z_*$。从 (2) 取一个二矩有正下界的系数 $p_R\to0$，在 $H_R=X-m_R$ 与 $H_R=X^2-z_R$ 二者中固定一种。则在 $\nu_R$ 下
$$
 E| (H_R)_{p_R}|\ge c'>0.                                         \tag{5}
$$
因为 $|(H_R)_{p_R}|\le C(1+Z)$，且原指数尾乘上 $O(V)$ 仍可忽略。以下给出局部取极限所需的细节。

用[原势能估计第 2 节](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/WICK_STATIC_ZH.md)，
$$
 \mathcal U=9\|\nabla X\|^2/2+Q/72,\qquad
 \mathcal L\mathcal U\le C-c_0\|\partial\mathcal U\|^2,
 \qquad \|\partial\mathcal U\|^2\ge Q^{3/2}/324 .
$$
$\mathcal U\le C(1+Q)$。取 $0<\alpha<c_0/2$，对 $e^{\alpha V\mathcal U}$ 用链法，得到
$\mathcal L e^{\alpha V\mathcal U}\le\alpha V e^{\alpha V\mathcal U}(C-c_0\|\partial\mathcal U\|^2/2)$。
在 $\mathcal U$ 大于固定 $M$ 时括号至多为 $-1$。用平滑、单调、凹且最终常数的截断作用于该指数，稳态积分后送截断上界至无穷，得 $E_\mu[e^{\alpha V\mathcal U};\mathcal U>M]\le C e^{\alpha V M}$。所以 $\nu_R P_t$ 下 $E Q\le C$ 一致成立，因其密度界在时间演化下保持。由原势能漂移式和 $\|b\|^2\le C(1+Q+\|\partial\mathcal U\|^2)$，还得到
$$
 \int_0^L E_{\nu_R}\|b(X_t)\|^2dt\le C(1+L).
$$

在空间周期延拓下取局部路径极限。由平移不变与带限，任一紧空间区域上漂移每一固定阶导数的时空平方积分期望有界，初态的局部 Sobolev 二矩有界，热浴的任意固定阶空间导数有 Brownian 时间增量矩界。漂移的时间原函数由 Cauchy 有 $1/2$ 阶连续模，结合空间 Sobolev 嵌入和紧嵌入，可取时间连续、空间局部光滑的联合子列极限。由 (2) 及 Markov 性，任一固定时间平移后的有限路径律都和原路径律相差趋零。因此极限是时空平稳的。热噪声协方差率收敛到
$2\int_{|k|\le1} e^{ik\cdot(y-y')}d^3 k$，未来增量对联合过去独立。对 Fourier 支撑紧含于开单位球的 Schwartz 测试，$P$ 在配对中消去，局部收敛和 $E Q\le C$ 给三次项的一致可积及空间尾控制，导数矩由带限光滑延拓给出，故原方程在这些测试上成立。与[旧无限盒构造](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/INFINITE_ZH.md)一样，不擅自规定球面原子的极限乘子值。

对任意固定边长 $L$ 的立方体 $C_L$，空间平移平均和三角不等式给
$$
 E_{\nu_R}\left|\frac1{|C_L|}\int_{C_L}e^{-ip_R\cdot y}H_R(y)\,dy\right|
 \ge E_{\nu_R}|(H_R)_{p_R}|.
$$
确实，对被积场先平移任意盒内位移，再乘该位移的反相位并在整盒平均，就精确得到那个 Fourier 系数。由四矩控制，左端可逐个固定 $L$ 取极限，故
$$
 \boxed{\quad E_*\left|\frac1{|C_L|}\int_{C_L}H_*(y)\,dy\right|\ge c'
             \quad\text{对每个 }L>0 .\quad}                         \tag{6}
$$
由平方可积和空间均值遍历定理，这等价于该观测投到空间平移不变子空间后有非零的一阶绝对矩（保留下界）。也可以直接对其空间谱使用立方窗的有界收敛，得到零波数的二阶谱质量至少为 $(c')^2$。这里以原稳态值为中心，因此包含改变了平均值的情形。若原极限对这两个中心化观测都无零波数原子，例如原极限空间遍历，则新极限和原极限不同。没有断言新极限是另一支有限盒不变律，更没有用它证明一阶相变。

## 3. 对移动慢峰的后果

若上述 (2)、(6) 的系综不存在，则沿所考虑序列，对任意 $h_R\downarrow0$，
$$
 \sup_{\omega\in\mathbb R,\ k\in B_R}
 \frac{M_{u_k-J_k}([\omega-h_R,\omega+h_R])}{s^2}\to0 .             \tag{7}
$$
确实，$u_k-J_k$ 是 $r_k$ 的稳定指数滤波加热浴的同一指数滤波。前者的传递模至多 $6/1.04$，后者总谱质量为 $D/d_k=o(s^2)$。对两者用谱投影的三角不等式，(7) 失败就给 (1)。进一步，若 $I$ 是任一上述窗口，$i,j\in B_R$，则
$$
  \|(M_{u_i,u_j}-M_{J_i,J_j})|_I\|_{\rm TV}=o(s^2).
$$
按谱测度的 Cauchy 及 $M_{u_j}(\mathbb R)\le s^2$ 即得。特别地这一结论控制窗口内任意收缩子带与相位。若从零模和第一壳开始，假定任一固定有限块都无上述系综，则对给定的 $h_R$ 和共同的全场峰值 $s^2$，可沿慢增长的完整壳数对角化，各项归一误差仍趋零。这一步没有声称删掉固定物理半径的球。

再若 $s^2=\max_p c_p$，且[记忆判据 (6)](MEMORY_ZH.md)之一成立，则纯二点配对在整个实频轴上的贡献都为 $o(s^2)$。从而任何在收缩窗口中保留峰值量级质量的真实长波信号，都须由剩余场的三至六阶连通相关（包括其与二点项的乘积）重现，或触发 (2)、(6) 的平稳极限。这里排查的是**慢峰的来源**。没有证明这些连通项不足，也没有证明原驱动下绝无第二种平稳极限。

若 $\max_{p\in B_R} c_p$ 与全场峰值未必可比，(1)–(7) 本身仍然可取块内尺度使用。此时将配对项忽略需另行验证 $\sum_{p\notin B_R}c_p^2=o(s^2)$。未对 Gate D 新增验收条件。
