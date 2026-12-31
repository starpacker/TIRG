# 主动驱动迫使宏观梯度支付真实的 Hessian 损耗

本篇直接使用原稳态 $\mu$ 和原半群 $P_t$。方法是把一次、二次场导数的**联合**方程同时保留。在二次导数中把总波数相同、分拆不同的项相减。三次力的二阶导数被精确消掉，主动驱动留下非零确定源。这个源不能被任意细的空间混合藏入一阶梯度中而不花费热耗散。

## 1. 主结论

沿用[原零场 M1](SIGNED_PATH_ZH.md)，$0\le\beta\le.234,\ a=.18\sqrt3$，$G=I-.12K,\ \sigma=\sqrt{2/V},\ D=1/V$。取任意实单位读出 $f(X)=\langle e,X\rangle$。记
$$
 U=\partial P_t f,\quad H=\sigma\partial^2 P_t f,\quad
 [F]=\int_0^\infty E_\mu F\,dt,\quad \mathcal N=[\|U\|_G^2].
$$
$\partial$ 始终是场坐标导数。$H$ 的无下标范数为 Hilbert–Schmidt 范数。$S$ 为任意固定实偶光滑 Fourier 乘子，支撑紧含于开单位球。若 $R\to\infty,\ \chi_e=V\operatorname{Var}_\mu f\to\infty$，则
$$
 \boxed{\quad
 \frac{[\|H\|^2]}{\mathcal N}\to0
 \quad\Longrightarrow\quad
 \frac{[(\int |SU|\,dy)^2]}{\mathcal N}\to0 .
 \quad}                                                            \tag{1}
$$
这里 $dy$ 是空间平均。$\mathcal N$ 在 $(1-.12)\chi_e/2$ 与 $\chi_e/2$ 之间。因此，只要任何固定内带的方向在上述尺度上具有非零宏观部分，真实二次导数就必须持续耗散严格正的比例。

该结论包含任意有界物理读出与 $SU$ 的配对，读出甚至可依赖场与时间。也允许同时有一部分梯度在次广延区域集中。取 $S=1$ 于某闭内球上，便特别适用于该球内任意实 Fourier 单模配对。以下证明不对尖球投影假设一致的非二次乘子界。

## 2. 两阶耗散

$J=Db(X)$，$\mathcal L$ 是场生成元。对一个向量 $v$ 写
$$
 B(v)=\beta\|v\|_G^2-\langle Gv,J^\top v\rangle .
$$
[R153](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)的完整配方给
$$
 \|\nabla v\|^2+\|Xv\|^2+\|v\nabla X\|^2\le C B(v).
                                                                    \tag{2}
$$
最后一项由保留的主动平方与 $\|\nabla Gv\|\le\|\nabla v\|$ 得出。对二阶张量令 $B_2$ 为相应的两槽之和，在另一槽以 $G$ 度量求迹，故也控制把 (2) 对所有行或列求和。原方程逐次求导得
$$
 \begin{aligned}
 (\partial_t-\mathcal L)U&=J^\top U,\\
 (\partial_t-\mathcal L)H&=(J^\top_1+J^\top_2)H+\mathcal F(U),\\
 \mathcal F(U)[v,w]&=\sigma\int U(-Xvw/3+2a\nabla v\cdot\nabla w)dy .
 \end{aligned}                                                     \tag{3}
$$
$\mathcal F$ 是两个带内方向的双线性型，故原球投影在上式空间配对中恰被消去。

记 $N$ 为实坐标数，$N/V\le C$。用复 Fourier 正交基求平方和，每个总波数至多有 $N$ 个分拆，每个空间导数只乘至多 1，得到
$$
 \|\mathcal F(U)\|^2\le C(\|XU\|^2+\|U\|^2).
$$
由稳态积分和 (3) 的一阶能量，
$$
 [B(U)+D\|\partial U\|_{G}^2]
       \le \beta\mathcal N+\tfrac12\|e\|_G^2 .
                                                                    \tag{4}
$$
坐标导数最后一槽总是按欧氏度量求和。尤其 $[\|\mathcal F(U)\|^2]\le C(\mathcal N+1)$。设 (1) 左边成立。把 (3) 第二式与 $H$ 在 $G\otimes G$ 度量中配对，$H_0=0$，由 Cauchy 得
$$
 [B_2(H)+D\|\partial H\|^2]=o(\mathcal N),\qquad
 [D\|\partial U\|^2]=o(\mathcal N).
                                                                    \tag{5}
$$
确实能量右边至多为 $C\beta[\|H\|^2]+C[\|H\|^2]^{1/2}[\|\mathcal F(U)\|^2]^{1/2}$。各式均可先在有限时间上积分，非负终点丢弃。固定盒、有限时间中，流的一阶导数有统一指数界，逐次变分与多项式漂移的各阶矩给出高阶导数的多项式增长界。稳态有所有多项式矩，故可用截断验证各式。需要去掉有号终点时，取 $t_j\to\infty$ 使 $E_\mu(\|U\|^2+\|H\|^2)(t_j)\to0$。这是由 (4) 和 $\mathcal N<\infty$ 保证的。

## 3. 高场半径部分不能藏匿梯度

即使 $U$ 选择了偏置很强的场，仍有统一的尾界
$$
 [\mathbf 1_{\rho\ge M}\|U\|^2]\le C(\mathcal N+1)/M,\qquad
 \rho=\|X\|^2,\quad M\ge1.                                          \tag{6}
$$
为证此式，取光滑非增 $0\le\chi_M(\rho)=\chi(\rho/M)\le1$，在 $[0,1/2]$ 等于 1、在 $[3,\infty)$ 为零的是 $\chi$，且 $-\chi'$ 在 $[1,2]$ 有严格正下界。写 $Q=\int X^4dy$。由[原漂移式 (3)](STEERING_ZH.md)，
$$
 \mathcal L\rho\le C-cQ,\qquad
 \mathcal L\chi_M\ge c M^{-1}Q\mathbf 1_{M\le\rho\le2M}-C/M,\qquad
 \|\partial\chi_M\|\le C/\sqrt M .
$$
后两式用 $\|\partial\rho\|^2=4\rho$ 和导数支撑。给 (4) 的计算加入乘子 $\chi_M$，用不变性
$$
 E_\mu \chi_M\mathcal L W
 =-E_\mu[W\mathcal L\chi_M+2D\partial\chi_M\cdot\partial W],
 \qquad W=\|U\|_G^2 ,
$$
右侧方括号此处仅为括号。交叉项由 (4) 和 Cauchy 控制，得 $[(\mathcal L\chi_M)W]\le C(\mathcal N+1)$。故
$$
 [|\mathcal L\chi_M|\|U\|^2]\le C(\mathcal N+1).
$$
用 $Q\ge\rho^2$ 得每个壳上的 (6)，再按 $M,2M,\ldots$ 求和。

## 4. 只保留主动项的张量

构造线性映射 $\mathcal T$，从实空间函数到实对称二阶张量，伴随按普通二次度量。要求
$$
 \mathcal T^*\mathcal F(U)=S U,\qquad
 \|\mathcal T\|_{\rm op}\le C_S .
                                                                    \tag{7}
$$
另需对 $\xi\in L^\infty$、在 $\rho\le3M$ 时有
$$
 |\langle (J^\top_1+J^\top_2)H,\mathcal T\xi\rangle|
 \le C_{S,M}\|\xi\|_\infty(\|H\|+\sqrt{B_2(H)}).
                                                                    \tag{8}
$$

用复 Fourier 基 $e_k$ 表示双线性型在 $(e_{-k},e_{-l})$ 上的值，记 $q=k+l$。坏项 $-\sigma\widehat{XU}(q)/3$ 与分拆无关，主动项是 $-2a\sigma(k\cdot l)\widehat U(q)$。取实偶光滑截断 $\psi$，紧支撑于开单位球内，在 $|k|\le3/4$ 严格为正，非负。对 $q$ 在 $S$ 支撑的开邻域，取权 $w(k,q)=\psi(k)\psi(q-k)$，置
$$
 t(k,q)=k\cdot(q-k),\quad
 m(q)=\frac{\sum_k w t}{\sum_k w},\qquad
 d(q)=\sigma^2\sum_k w(t-m(q))^2 .
$$
求和指标 $k$ 取全格点，允许 $q$ 为连续变量。对充分大盒，$d(q)$ 一致离零。因为 Riemann 和及其任意固定阶 $q$ 导数一致收敛到对应积分，而 $w$ 在 $q/2$ 附近严格为正、$t$ 在其中不恒定。

记 $s_0(q)$ 为 $S$ 的符号，定义
$$
 (\mathcal T\xi)_{k,l}
   =-\frac{\sigma s_0(q)}{2a\,d(q)}w(k,q)[t(k,q)-m(q)]\widehat\xi(q).
$$
符号支撑外延零。张量对换两槽保持不变，对同时换号满足实共轭性。分拆求和即给 (7) 第一式，平方和用系数 $O(\sigma)$ 且每个分拆族大小至多 $N$，得到第二式。更重要的是对每个固定 $k$，把另一槽视为空间函数 $\phi_k$，则
$$
 \|\phi_k\|_\infty\le C_S\sigma\|\xi\|_\infty .
$$
这是因为除去无害的平面波平移与 $\sigma$，该行是作用于 $\xi$ 的光滑紧支 Fourier 乘子，其符号的前六阶导数一致有界。周期化核的一范数由欧氏逆变换及分部积分控制。于是
$$
 \sum_k(\|\phi_k\|^2+\|X\phi_k\|^2)\le C_S(1+\rho)\|\xi\|_\infty^2.
$$
将 $H$ 的相应行写为 $v_k$，三次项由 $\sum\|Xv_k\|^2$ 与上式支付，主动项由 $\sum\|v_k\nabla X\|^2$ 与 $\sum\|\nabla\phi_k\|^2$ 支付。结合 (2) 得 (8)。这些平方和对实基与复基相同。

另在 $\rho\le3M$ 有
$$
 \|S J^\top U\|_1\le C_{S,M}(\sqrt{B(U)}+\|U\|).
                                                                    \tag{9}
$$
的确 $X^2 U$ 的一范数由 $\|X\|\|XU\|$ 控制。主动项为 $-2a S\,\operatorname{div}(U\nabla X)$，导数落在光滑乘子即可。

## 5. 有界非线性联合测试

取 $\theta(z)=z/\sqrt{1+z^2}$，$\psi_\epsilon(z)=\epsilon\tanh(z/\epsilon)$。这里 $\psi_\epsilon$ 与上节的频率截断无关。记
$$
 r=\|U\|_G,\qquad A=SU/r,\qquad C=\mathcal T^*H/r,\qquad
 F(U,H)=r^2\int\theta(A)\psi_\epsilon(C)\,dy .
$$
在 $r=0$ 取 $F=0$。实际微分先以 $r_\delta=\sqrt{r^2+\delta^2}$ 替换 $r$，在每盒每有限时段上计算，再让 $\delta\downarrow0$。有
$$
 |F|\le\epsilon r^2,\qquad
 \|F'\|\le C_{S,\epsilon}r,\qquad
 \|F''\|_{\rm op}\le C_{S,\epsilon}.
                                                                    \tag{10}
$$
正则化时把右侧 $r$ 换为 $r_\delta$。验证中可先把 $r$ 当作独立正标量。对 $SU,\mathcal T^*H$ 每求一次导产生 $1/r$，用 (7) 和空间 Cauchy 控制。对 $r$ 求导还会出现 $A\theta'(A),A^2\theta''(A),C\psi_\epsilon'(C),C^2\psi_\epsilon''(C)$，均有界。最后 $\|r_\delta'\|\le1,\ \|r_\delta''\|\le1/r_\delta$，得 (10)。因此二阶项可直接按上界估计，无需在 $U=0$ 指定其极限。

把 $\chi_M(\rho)F(U,H)$ 代入稳态积分的 $\partial_t-\mathcal L$，首末端为零（首端 $H_0=0$）。保持 $M,\epsilon$ 固定，用 $\mathcal N$ 归一。逐一核对各项如下。

* 乘子生成项由 (10) 及第 3 节给 $O(\epsilon)$。乘子的交叉扩散项由 (10)、$\|\partial\chi_M\|\le C/\sqrt M$、Cauchy 与 (5) 给 $o(1)$。$F''$ 引起的全部扩散项由 (5) 与 (10) 给 $o(1)$。
* 对 $U$ 的漂移，
$$
 F_U[J^\top U]
 =r\int\theta'(A)\psi_\epsilon(C)\,S J^\top U\,dy
 +\langle GU,J^\top U\rangle\!
       \int [2\theta\psi_\epsilon-A\theta'\psi_\epsilon
                              -C\theta\psi_\epsilon']dy .
$$
第二项的积分绝对值至多 $C_0\epsilon$，因为 $|z\psi_\epsilon'(z)|\le C_0\epsilon$。第一项用 (9)。再用 (4) 得归一化后至多 $C_{S,M}\epsilon$。
* 对 $H$ 的两槽线性漂移，导数是 $r\,\mathcal T(\theta(A)\psi_\epsilon'(C))$。代入 (8)，用 (5) 和 (1) 左边得 $o(1)$。
* 余下的二阶源由 (7) **精确**给出
$$
 F_H[\mathcal F(U)]
   = r^2\int A\theta(A)\psi_\epsilon'(C)\,dy .
$$
其符号非负。上面各式中，凡 $r=0$ 的一阶项均按零处理，这由 (10) 的正则化直接保证。

合并以上估计，
$$
 \limsup \frac{[\chi_M r^2\int A\theta(A)\psi_\epsilon'(C)dy]}{\mathcal N}
 \le C_{S,M}\epsilon .
$$
固定 $\epsilon$ 时，可将 $\psi_\epsilon'$ 替换为 1，误差趋零。确实以时间、场、空间的联合测度乘 $r^2/\mathcal N$ 得概率律，$A$ 在此律下二矩有界，$C$ 的二矩由 (7) 及 (1) 左边趋零。再令 $\epsilon\downarrow0$，故固定 $M$ 时去掉该因子后的非负表达式趋零。最后由 $\int |A|dy\le C_S$ 及 (6) 去掉 $\chi_M$。空间 Cauchy 给
$$
 \left(\int |A|dy\right)^2
 \le\left(\int A\theta(A)dy\right)\left(\int\sqrt{1+A^2}\,dy\right)
 \le C_S\int A\theta(A)dy .
$$
乘 $r^2$ 后积分即为 (1)。

## 6. 能判定与未能判定的部分

在 $[\|U\|_G^2]$ 尺度上，若固定内带宏观分量有正下界，真实 Bochner 预算 (4) 中必须扣掉严格正的热耗散。该结论直接使用实际两阶场导数和不变律。把三次项与主动项各自取绝对值会丢掉式 (7) 的独立确定源。这里没有给出能压过整个负质量的损耗数值，也未排除全部次广延集中或边界壳成分。
