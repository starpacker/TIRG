# 从冻结 profile 到原 M1 真正自适应方向的强范数界

**结果和边界。** 对原 M1、\(-.234\le\tau\le0\)、\(R\ge60\)、\(D=1/V\)、\(V=R^3\)，空间采用物理环面上的归一化积分。\(\rho\) 为真实稳态。以下给出两个无条件估计。\(u=u(X,y)\) 可任意依赖完整场和空间点，\(\partial\) 为场坐标微分，\(\nabla\) 为空间微分。概率与空间联合范数记 \(\|\cdot\|_{r,\rho\times y}\)。

\[
 \begin{split}
 \|u\|_{4/3,\rho\times y}^2 &\le C E_\rho\int [X^2u^2+D|\partial u|^2],\\
 \|u\|_{3/2,\rho\times y}^2 &\le C E_\rho\int [X^2u^2+D|\partial u|^2+|\nabla u|^2].
 \end{split}                                                    \tag{1}
\]
第一式不要求空间带限。第二式用于 u 在原保留空间时，特别涵盖真实整向量 \(\partial P_t q\)，没有对 u 先冻结或规定 Fourier 支撑维数。常数独立于 R、τ、u。第二式实际得到带随机权重的二次型下界，权重的负三阶矩一致有界。

这给出真正自适应情况下的控制，但左侧不是二范数；趋于集中在罕见区域的方向仍可能逃避。下文不声称固定负质量有统一切向 gap。所有推导为解析，未作物理积分或读取确认集。主要输入是 R104、R106 的真实扩散估计。

## 1. 条件点值创新

固定 \(T=10^{-4}\)，从任意完整初态 x 出发，期望记 \(E_x\)。\(0<h\le T\)。取任一归一保留向量 \(a_y\) 与点值再生向量 \(d_y=N^{-1/2}\sum_j e_j(y)e_j\) 的重叠至少 .32。这里 N 为原保留实模数，\(4\le n=N/V\le4.4\)。记

\[
 Q_h(x,y)=\int_{T-h}^T E_x\|X_s a_y\|_2^2 ds,\qquad d=10^{-3}.
\]

**若 \(Q_h\le d\)，则真实终端 \(z=X_T(y)\) 对最后 h 内的一次独立热噪声有有号重叠**

\[
 G_h=h^{-1/2}\int_{T-h}^T a_y\cdot dW_s,\quad
 E_x[z G_h]\ge .25\sqrt{2 n h},\qquad \operatorname{Var}_x z\ge h/2. \tag{2}
\]

证明。令 \(F(X)=\langle d_y,X\rangle=X(y)/\sqrt N\)，\(w_s=\partial P_{T-s}F(X_s)\)。用 R106 第 1 节保留完整平方的能量和 \(G=I-.15K\) 得到
\[
 \|w_s\|_2\le e^{.234h}/\sqrt{.85},\quad
 \int_{T-h}^T E_x\|X_s w_s\|^2ds\le 15 A_h,\quad
 \int_{T-h}^T E_x\|w_s\nabla X_s\|^2ds\le80 A_h,
 \quad A_h=(1+.468 h e^{.468h})/2 .
\]
这些不等式只要求终端 \(\|d_y\|=1\)，不依赖其空间上确界。将 \(dw_s=-Db(X_s)^*w_s ds+\sqrt{2D}\,\partial w_s dW_s\) 与 \(a_y\) 配对。线性项用 \(\|K\|\le1\)，三次项用 \(\langle X_s a_y,X_s w_s\rangle\)，主动项用 \(\|\nabla a_y\|\le1\)，故末窗上
\[
 |E_x\langle a_y,w_s\rangle-\langle a_y,d_y\rangle|
 \le9.234 h e^{.234h}/\sqrt{.85}+\sqrt{15 A_h d}/6+2a\sqrt{80 A_h h}<.056
\]
其中 \(a=.18\sqrt3\)。于是 \(E_x\langle a_y,w_s\rangle>.25\)。对鞅 \(P_{T-s}F(X_s)\) 与 \(G_h\) 作 Itô 协方差即得 (2)。h 可依赖 x 和 y，因为在每个条件试验开始时已指定，不能依赖后续创新。

## 2. 真实自适应场的条件转移

记 \(U=u(X_T,y)\)，\(m(y)=E_x U\)，\(\mu(y)=E_x z\)。先考虑有界光滑测试，最后以有限 R 截断和 Sobolev 逼近延拓。由 R104 的转移 Poincaré，
\[
 \sigma_U^2=\operatorname{Var}_x U\le C_T D E_x|\partial U|^2,
 \quad C_T=(8/3)(e^{.468T}-1)/.468<.00027.
\]
由真实梯度鞅变差界，\(z-\mu\) 是代理方差 \(n C_T\) 的次高斯变量，其二矩和四矩分别不超过 \(n C_T\)、\(16(n C_T)^2\)。任意 x,y 上由 \(\mu m=E_x zU-\operatorname{Cov}_x(z,U)\) 得
\[
 \mu^2 m^2\le 2E_x z^2U^2 + 2 n C_T\sigma_U^2.                     \tag{3}
\]
若 \(Q_h\le d\)，还成立
\[
 h E_x U^2\le C [E_x z^2 U^2+D E_x|\partial U|^2].                 \tag{4}
\]
当 \(|\mu|\ge1\) 由 (3) 和 \(h\le1\) 即得。当 \(|\mu|<1\)，由 (2)，
\[
 \sqrt{h/2}|m|\le |E_x G_h zU|+|E_x G_h z(U-m)|
 \le \sqrt{E_x z^2 U^2}+\sqrt{E_x G_h^2 z^2}\,\sigma_U .
\]
最后系数一致有界，由 \(E_x G_h^4=3\) 和 z 的中心四矩即证。没有假定方向与噪声独立。

## 3. 单边时间极大算子给强 4/3 次界

取 \(a_y=d_y\)，其平移核 \(K_y(r)=a_y(r)^2\) 满足 \(\int K_y(r)dr=\int K_y(r)dy=1\)。令
\[
 g(x,y)=\sup_{0<h\le T}Q_h(x,y)/h .
\]
单边时间极大函数记 \(M^-f(t)=\sup_{0<h\le T} h^{-1}\int_{t-h}^t |f(s)|ds\)。对任意稳态过程，\(E|M^-f(T)|^2\le C E|f(T)|^2\)。这是实线上 Hardy–Littlewood 极大不等式应用于每条截到 \([0,2T]\) 的轨道，再在 \([T,2T]\) 上取时间和概率平均。为明确常数的一致性，也可直接把长度 h 的左区间放进长度 \(2h\) 的中心区间，用一维覆盖给弱 (1,1) 界。对高度 \(\lambda\) 只保留 \(|f|>\lambda/2\) 的部分，再将尾概率以 \(2\lambda d\lambda\) 积分即得强二阶界。这里可对有理 h 取上确界。

将上确界移入条件期望，由 Jensen、稳态、双归一核及真实 \(E_\rho\int X^4\le C\) 得
\[
 E_{x\sim\rho}\int g(x,y)^2dy
 \le E\int |M^-[\|X_\cdot a_y\|^2](T)|^2 dy
 \le C E\int(\int K_y(r)X_T(r)^2 dr)^2dy\le C.
\]
取 \(h(x,y)=\min(T,d/(1+g))\)，则 (4) 处处适用，且 \(E_{x\sim\rho}\int h^{-2}\le C\)。对 \(x\sim\rho\)、真实条件路径与 y 的乘积积分，用 Hölder 得
\[
 (E\int |U|^{4/3})^{3/2}\le(E\int h U^2)(E\int h^{-2})^{1/2}.
\]
结合 (4) 和平稳性即得第一式。

## 4. 更强的 3/2 次界，分开旧场的大振幅和真实运动

这里假设 \(u(X,\cdot)\) 为原保留空间向量。取 \(a_y\) 是用固定实偶光滑乘子 \(0\le\phi\le1\) 作用在 \(d_y\) 上再归一的向量。\(\phi\) 在物理半径 .5 内为 1，半径 .9 外为 0。因 \(\phi\ge\phi^2\)，重叠至少
\(\langle a_y,d_y\rangle\ge\sqrt{N_{.5}/N}>\sqrt{.47/4.4}>.32\)（R106 的格点计数）。\(K_y=a_y^2\) 仍双归一。对任意固定 A，在环面物理距离下有
\[
 \int_{|r-y|>L} K_y(r)dr\le C_A L^{-A},\quad L\ge1.               \tag{5}
\]
确实，乘子核为固定 Schwartz 核的周期化乘以环面物理体积，再除以模长 \(\asymp\sqrt V\)，平方后归一化积分恰消去体积因子。这里改的是证明测试向量，原球投影保持不变。

令 \(B(x,y)=\int K_y(r)E_x[(M^-|b(X_\cdot)(r)|)(T)^2]dr\)，其中 b 为原实际全场漂移。由单边极大不等式，
\[
 E_{x\sim\rho}\int B\le C E_\rho\|b\|^2\le C.
\]
最后一步只需势能的稳态恒等式。写 \(b=-\partial U_0+A\)，\(U_0=9\langle X,KX\rangle/2+\tau\|X\|^2/2+\int X^4/72\)，\(A=aP|\nabla X|^2\)。\(E LU_0=0\)，\(D\Delta_X U_0\le C(1+\|X\|^2)\)，\(\|A\|^2\le C\int X^4\)（只对带限 X 用光滑延拓的导数乘子），Young 给出结论。

在 \([T-h,T]\)，真过程写成
\[
 X_s(r)=\mu(r)+(X_T(r)-\mu(r))-\int_s^T b(X_v)(r)dv-\sqrt{2D}(W_T-W_s)(r).
\]
以四项平方和乘 4 控制，时间积分和条件平均后
\[
 Q_h\le 4h\int K_y(r)\mu(r)^2dr+4hn C_T+4h^3 B+4nh^2.           \tag{6}
\]
这里漂移平方先对每条路径使用 \((\int_s^T|b|)^2\le h^2 (M^-|b|)^2\)，不能把极大算子直接用于 \(|b|^2\) 后依赖一般不成立的强一阶界。后两项中纯热噪声与前面的中心方差项之和在本窗不超过 \(d/4\)。

取二进制窗 \(h_j=T2^{-j},\ L_j=h_j^{-1/10}\)，\(j=0,1,\ldots\)。依赖 x,y 取满足下列两式的最大 \(h=h_j\)：
\[
 4 h^3 B\le d/4,\qquad
 4 h\int_{|r-y|>L_j} K_y(r)\mu(r)^2dr\le d/4.                  \tag{7}
\]
其倒数三阶矩一致有界。第一项阈值单独产生的逆三阶至多 \(T^{-3}+32B/d\)。第二项由 (5) 和 \(E\mu(r)^2\le C\)，其在 j 失败的概率对 x,y 平均至多 \(C_A h_j^{1+A/10}\)。若终选 j 大于 0，前一档至少一项失败；前一档第一项失败时直接以 B 控制，否则以第二项失败概率乘 \(8 h_{j-1}^{-3}\) 后对 j 求和，取 \(A>20\) 即收敛。故
\[
 E_{x\sim\rho}\int h^{-3}dy\le C.                               \tag{8}
\]
窗的选择只依赖条件期望与初态，且两约束随窗缩小单调变易，故几乎处处存在。

## 5. 已有高势的邻域直接吸收，允许 u 随场旋转

若 \(Q_h\le d\)，直接用 (4)。否则由 (6)–(7)，
\[
 W=\int_{|r-y|\le L_j}K_y(r)\mu(r)^2dr> d/(16h).
\]
注意 m 只是给定初态后的条件均值，未把真实 U 换成 m。以 \(K_y\mu^2/W\) 在该球中作概率平均，得到
\[
 h|m(y)|^2\le (32/d)h^2\int K_y(r)\mu(r)^2 m(r)^2 dr
 +2h_j\sup_{|r-y|\le L_j}|m(y)-m(r)|^2.                       \tag{9}
\]
第一项积分用 \(h\le T\)、核的双归一和 (3) 控制。第二项虽有随 x,y 变化的窗口，却可对所有档求非负和。对带限向量场 g 有
\[
 \int \sup_{|r-y|\le L}|g(r)|^2dy\le C(1+L)^3\int |g|^2 .
\]
这是因为将 g 与单位球内为 1 的光滑乘子之核卷积不改变 g，半径 1 内的平移上确界仍受可积 Schwartz 包络的周期化控制，应用 Young 不等式，再以 \(C(1+L)^3\) 个单位球覆盖物理半径 L 的球。对 \(g=\nabla m\) 用此式和线段积分，则 (9) 第二项的空间积分至多
\[
 C\sum_{j\ge0} h_j L_j^2(1+L_j)^3\,\|\nabla m\|^2
 \le C\|\nabla m\|^2\le C E_x\|\nabla u(X_T)\|^2.
\]
因为 \(h_j L_j^5=h_j^{1/2}\)。加回 \(h\sigma_U^2\)，用转移 Poincaré 及 (4)，最终得到
\[
 E\int h(x,y)U^2dy\le C E_\rho\int [X^2u^2+D|\partial u|^2+|\nabla u|^2].
\]
这里左侧先对 \(x\sim\rho\)，再对真实转移取平均，绝未将 h 与 U 作独立化。与 (8) 一并使用 Hölder，
\[
 (E\int |U|^{3/2})^{4/3}\le (E\int h U^2)(E\int h^{-3})^{1/3}.
\]
这证明 (1) 的第二式。

## 6. 精确剩余缺口

以 \(\nu=\rho\times dy\)，记 \(\mathcal B(u)\) 为 (1) 第二式中不含常数的右侧，令 \(\|u\|_{2,\nu}=1\)。所得无条件结果可重写为
\[
 \mathcal B(u)\ge c \left(\int |u|^{3/2}d\nu\right)^{4/3}
 \ge c\exp[-\operatorname{Ent}_{\nu}(u^2)/3].
\]
最后一步是在概率 \(u^2d\nu\) 下使用 Jensen。对真实稳态灵敏度
\(u_t=\partial P_t q\) 亦可先对 t 积分再归一，将 \(f=(\int_0^\infty |u_t|^2dt/H_0)^{1/2}\)，\(H_0=\chi_q/2\)。无需假设 f 带限，因为上面的 h 与 u 无关，逐个 t 对带限 \(u_t\) 使用加权式，随后再用 Hölder。于是
\[
 \frac{1}{H_0}\int_0^\infty\mathcal B(u_t)dt
 \ge c\|f\|_{3/2,\nu}^2
 \ge c\exp[-\operatorname{Ent}_{\nu}(f^2)/3].
\]
由 R106 的完整平方和实际 Bochner 恒等式，左侧不超过 \(C_0(b_-+1/\chi_q)\)。因此若 \(b_-+1/\chi_q\to0\)，真实时间积分灵敏度的归一化概率密度必须满足
\[
 \operatorname{Ent}_{\nu}(f^2)\ge 3\log\big(1/(b_-+1/\chi_q)\big)-C.
\]
这既不是热力学熵产生也不是相机 KL。若要得到统一正杀灭率，还缺实际灵敏度不向低权重区域集中的证书；即使获得该证书，当前常数也不足以支付 −.234。单有负三阶矩确实不够在抽象加权式中恢复完整二范数，例如取测度 \(\varepsilon^3\) 的集合，在其中令 h=ε、其余为 1，归一化测试函数只支持于该集合，则 \(\int h^{-3}\le2\) 而 \(\int h u^2=\varepsilon\)。这是抽象权重反例，不是原 M1 的反例。

输入为原主线 299830ae836ed6f5930f40aa8b8029b21427f1be 下
`final_20261231/ROUND_104_TRUE_RANDOM_KILLING/REPORT_ZH.md` 和
`final_20261231/ROUND_106_DIMENSION_FREE_FROZEN_PROFILE_KILLING/REPORT_ZH.md`。实际模型上的两次范数提升可与既有同步差分结果并列，但没有据此改判 D-1。
