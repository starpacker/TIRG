# 原零场 M1 的低频易感上界与负质量必要尺度

**结论。** 原固定驱动、球截断、真实连续稳态下，裸质量 τ=0 时，任一单位实 Fourier 坐标均有
\[
 \chi_e=V\operatorname{Var}(\langle e,X\rangle)\le C V^{1/4}=C R^{3/4}.
\]
这排除了该处的 \(\chi_e\asymp R^{2-\eta}\)（\(\eta<5/4\)）。向负质量方向，对任意 \(0<\epsilon<1\)，在 \(-.234\le\tau\le0\) 记 \(b_-=\max(-\tau,0)\)，则
\[
 \chi_e\le C_\epsilon V (b_-+V^{-1/4})^{3-\epsilon}.
\]
若标准化坐标任意一个高于二阶的固定绝对矩一致有界，第二式可取 \(\epsilon=0\)。因此在常规 \(0\le\eta<1/2\) 临界候选上，后者要求 \(b_-\gtrsim R^{-(1+\eta)/3}\)，无形状假设时排除 \(b_-=O(R^{-\alpha})\) 且 \(\alpha>(1+\eta)/3\)。

**边界。** 仍允许固定负质量（尤其 −.234、−.15625）。上界本身仍可发散，没有证明相关长度有界，没有确定动态指数，也没有在整个原路径上裁决 D-1。以下比较过程只用于证明，零新增物理积分，未访问确认集。

## 1. 真实同步差分与带限耗散

物理环面边长 \(2\pi R\)，空间积分归一为平均，\(V=R^3\)。原实 Fourier 空间保留 \(|k|\le R\)，\(K=-\Delta\) 的本征值为 \(|k/R|^2\)。扩散系数 \(1/V\)，
\[
 B(X)=-9KX-\tau X-PX^3/18+aP|\nabla X|^2,\qquad a=.18\sqrt3.
\]
由同一真实稳态独立抽取两个初态 \(X_0,Y_0\)，随后使用同一 Brownian 噪声。两条轨道每个时刻的单边分布都是原稳态。取 \(s=.12,G=I-sK\)，\(w=X-Y=Gv\)，\(M=\langle v,Gv\rangle\)。记
\[
 D=\|\nabla v\|_2^2+\|Xv\|_2^2+\|v\|_4^4.
\]
R63 的常度量估计可逐场直接重算。对任意背景 Z，
\[
 \langle v,DB(Z)Gv\rangle
 \le -\tau M-\langle v,G[(9-6a^2/s)K+6a^2K^2]v\rangle
       -(1-4s)\|Zv\|^2/6.
\]
因为 \(\langle Kv,Z^2v\rangle=\|\nabla(Zv)\|^2-\|v\nabla Z\|^2\)，乘积频率至多 2，且主动交叉项 \(2a\langle v\nabla Z,\nabla Gv\rangle\) 可与 \(-s\|v\nabla Z\|^2/6\) 配方。这里 \(9-6a^2/s=4.14>0\)，\(G\ge .88I\)。

沿 \(Z=X-\theta w\) 积分，点态
\(\int_0^1Z^2d\theta=X^2-Xw+w^2/3\ge (X^2+w^2)/16\)（二阶矩阵严格正定）。又
\[
 \|wv\|_2\|v\|_4^2\ge\langle w,v^3\rangle
 =\|v\|_4^4-3s\|v\nabla v\|_2^2\ge(1-3s)\|v\|_4^4
\]
由 \(\nabla(v^2)=2v\nabla v\) 和同一带限界。于是存在绝对常数 \(c>0\) 使
\[
 M'\le 2b_-M-cD,\qquad D\ge M^2. \tag{1}
\]
这个路径不等式保留空间梯度、随机选择的真实场和同步差的四次耗散。特别 \(\|w\|^2\le M\)，在 \(t>0\) 且 \(b_-t\le 2\) 时有逐路径 \(M(t)\le C/t\)。

## 2. 冷区的空间平均控制

以下用到实际平稳 score \(S=\nabla_X\log\rho\) 的全局界
\[
 E(\|S\|/V)^{2p}\le C_p\quad(p=1,2,\ldots). \tag{2}
\]
这沿用 R28、R31 对原场的估计。简要复核如下。令 \(Q=\int X^4\)，\(A=\int X^2|\nabla X|^2\)，\(U=\|PX^3\|^2\)。利用带限梯度四次界 \(\int|\nabla X|^4\le9A\)、\(U\ge Q^{3/2}\)，Itô 给
\(LQ\le-U/9-4(27-81a^2)A+C(1+Q)\)，\(\Gamma(Q)=16U/V\)。对 \(Q^p\)，大 Q 吸收扩散校正，小 Q 用 \(U\le NQ^{3/2}\)，\(N=\dim P=O(V)\)，故 \(E Q^p\le C_p\)。固定有限维时可先用径向 Lyapunov 控制多项式矩再对稳态求期望。对单位实 Fourier 方向 d，以 \(\theta(t)=t\) 对 \(\theta\partial_d P_{1-t} f(X_t)\) 用 Itô 并与终端鞅配对，得到
\[
 -S_d(X_1)=E\left[\sqrt{V/2}\int_0^1(d-t DB(X_t)d)\cdot dW_t\mid X_1\right].
\]
\(\|DB(X)d\|^2\le C(1+Q)\) 一致，故由鞅矩不等式有 \(E|S_d|^{2p}\le C_p V^p\)。对 \(N\) 项使用凸性给 (2)。不需任何单点高阶场矩，也不将单 Fourier 方向的结论外推到局域方向。

令空间分成等大块 B，每边含 m 个等距点，每块 \(d=m^3\) 点，m 为与 R 无关的整数。每轴总点数 \(L=m\lfloor R/m\rfloor\)，\(R\ge 2m\)。网格间距 \(h=2\pi R/L\in[2\pi,4\pi]\)，物理块边长 mh。网格用同一 \(y\in[0,h)^3\) 平移，点始终留在各自小格内。令
\[
 U_X(x)=\min(1,X(x)^2),\quad h_B=\fint_B U_X,\quad
 A_X=\operatorname{avg}_B h_B^{-1}.
\]
**对每个固定整数 p，取 m 足够大（依赖 p），有 \(E A_X^p\le C_p\)，一致于 R。**

证明。记全部点的实取值为 \(z=JX\)。对所有 y，矩阵 \(JJ^T\) 的特征值为 \(L^3\) 乘各同余类在频率球内的计数。实正交基与复 Fourier 基给相同核。每类都有代表元分量绝对值不超过 \(L/2\)，半径至多 \(\sqrt3 L/2<R\)。所以 \(JJ^T\ge L^3I\)。常右逆 \(H=J^T(JJ^T)^{-1}\) 满足 \(\|H\|\le L^{-3/2}\)。

对 \(u>0\) 令 \(r_B=(u+|z_B|^2)^{-1}\)，\(F=\sum_B r_B\)，向量场 \(g_B=z_B r_B\)。则 \(\|g\|^2\le F\)，
\[
 \mathrm{div}_z(gF^{p-1})\ge (d-2)F^p-2(p-1) F^{p-2}\sum_B r_B^2
 \ge(d-2p)F^p .
\]
取 \(d>2p\)。用实际稳态对 \(HgF^{p-1}\) 分部积分。由 \(JH=I\)、Hölder 和 (2)，
\[
 (d-2p) E F^p\le L^{-3/2} E[\|S\|F^{p-1/2}],
 \qquad E F^p\le (d-2p)^{-2p} L^{-3p} E\|S\|^{2p}\le C_p V^p .
\]
有 u 正则时向量场有界，可先截断再取极限。取 \(u\downarrow0\)。每块的离散平均 \(d^{-1}\sum_{i\in B} U_X(x_i)\) 至少 \(d^{-1}\min(1,|z_B|^2)\)，其倒数至多 \(d(1+|z_B|^{-2})\)。先对共同平移 y 平均，再由 Jensen、块数 \(L^3/d\asymp_p V\) 即证。整个论证保持精确锐球 P，没有假设位置独立、单点条件 Poincaré 或 Gibbs 分布。这个结果是空间平均的高阶矩，不是逐块高阶负矩。

## 3. 从真实局部耗散到全局同步速度

在每个 B 上写 \(\bar v_B=\fint_B v\)。因为 \(U_X\le1\)，
\[
 h_B |\bar v_B|^2\le 2\fint_B X^2v^2+2\fint_B|v-\bar v_B|^2.
\]
块 Poincaré 常数至多 \((4m)^2\)。再将 \(v-\bar v_B\) 加回，得分块常值函数 \(h(x)=h_B\) 满足 \(\int h v^2\le C_p D\)。特别
\[
 \left(\int|v|\right)^2\le C_p A_X D,\qquad
 M\le\int v^2\le (\int h v^2)^{1/3}(\int h^{-1})^{1/3}(\int v^4)^{1/3}
 \le C_p D^{2/3} A_X^{1/3}. \tag{3}
\]
令 \(m_2(t)=E M(t)\)（此处仅为均值，勿与网格 m 混用）。由 (1)、(3)、Hölder、两边缘稳态，有
\[
 m_2'\le2b_-m_2-c_p m_2^{3/2},\qquad
 m_2(t)\le C_p/t^2\quad(0<t\le2/b_-).
\]
最后一步可对 \(e^{-2b_-t}m_2\) 直接积分，\(b_-=0\) 时无时间上限。故对 \(T\ge1,b_-T\le1\)，
\[
 \fint_T^{2T} E D(t)dt \le C_p/T^3 .
\]
令随机时刻 \(t\sim\operatorname{Unif}[T,2T]\) 独立于轨道。对任一单位实 Fourier e，\(Ge\) 一致有界，\(\langle e,w\rangle=\langle Ge,v\rangle\)。由 (3) 及 Hölder，\(1\le r<2\)，选整数 \(p\ge r/(2-r)\) 即得
\[
 E_{t,X,Y}|\langle e,X_t-Y_t\rangle|^r\le C_r T^{-3r/2}. \tag{4}
\]
尤其 r=1 只需 p=1。所有乘积都对同一真实场、内生差分取期望，未拆成独立因子。

## 4. 还原稳态易感和 τ=0 的尾部增强

记 \(f(X)=\langle e,X\rangle\)，\(m_f=E_\rho f\)。固定 t，输入 Brownian 路径 W，令 \(H_t(W)=E_{X_0\sim\rho} f(X_t(X_0,W))\)。在同一噪声下对独立初值 Jensen，得 \(E|f(X_t)-H_t|^r\le E|\langle e,X_t-Y_t\rangle|^r\)。至此无需把 \(P_t f\) 的条件均值与 H 混同。

对 W 加 Cameron–Martin 位移 h，(1) 的差分不等式多出 \(2\sqrt{2/V}\langle v,\dot h\rangle\)，故初值相同的终态差满足
\[
 |\delta f(X_t)|\le C V^{-1/2} e^{b_-t}\sqrt{t}\;\|\dot h\|_{L^2(0,t)} .
\]
H 同样满足。由标准 Gaussian Lipschitz 集中，\(E H_t=m_f\)，在上述时间窗 \(P(|H_t-m_f|>u)\le2\exp(-cVu^2/T)\)。也可由实际半群鞅表示得到这一界。由稳态、(4) 和三角不等式，
\[
 E_\rho |f-m_f|^r\le C_r [T^{-3r/2}+(T/V)^{r/2}],\qquad
 P_\rho(|f-m_f|>u)\le C_r u^{-r}T^{-3r/2}+2e^{-cVu^2/T}. \tag{5}
\]

* **τ=0。** 对每个 \(y\ge1\) 取 \(u=yV^{-3/8}\)，\(T=yV^{1/4}\)，以 r=1 代入 (5) 得 \(P\le C y^{-5/2}+2e^{-cy}\)。对 y 的尾积分给 \(E(f-m_f)^2\le C V^{-3/4}\)，即开头第一式。相同推导适用于任意有界正质量窗 \(0\le\tau\le C_0\)，此时 (2) 中常数可依赖 \(C_0\)。
* **负质量。** 取 \(T=(b_-+V^{-1/4})^{-1}\)（足够大的 R），\(T^4\le V\)。从 (5) 得 \(\|f-m_f\|_r\le C_r T^{-3/2}\)。R28 的 Q 矩保证 \(\|f-m_f\|_4\le C\)，插值 \(1/2=\alpha/r+(1-\alpha)/4\)，\(\alpha=r/(4-r)\uparrow1\)，故 \(\chi_e\le C_\epsilon V T^{-3+\epsilon}\)。若标准化高阶矩有界，直接在 L¹ 与该高阶间插值得 \(\|f-m_f\|_2\le C\|f-m_f\|_1\)，因而无需损失 \(\epsilon\)。

## 5. 与原计划的接口和复核

相对于 R63–64 和 R104，选择偏差由 secant 的四次耗散和稳态分块负矩共同支付。没有将固定维数的压缩 gap 外推至全空间。若目标为 \(\chi\asymp R^{2-\eta}\)，\(\eta<1/2\)，则在标准化矩有界时 \(V^{-1/4}=R^{-3/4}=o(R^{-(1+\eta)/3})\)，故负质量的必要尺度如开头所述。第二矩长度还需要联合控制 \(P(0)/P(k_{\min})\)，不能从本结果直接推出其有界。固定负质量时差分法允许 \(M=O(b_-^2)\) 的残余，本结果没有排除原真正有争议的负质量临界性。

来源为计划基线 89f8fb41ab23c4d13fc066eb67f0b8c9e5168f3a 下
`goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_overnight_three_gate_20261230/`
的 ROUND_28、ROUND_31、ROUND_63 和 ROUND_64。对照 a280933ef46a001ec4fc349270993e3f7dcccd5b 的 ROUND_104_TRUE_RANDOM_KILLING。旁附 `python3 check_sync_hardy.py` 仅用标准库核验系数、投影格点计数、分块 Hardy 代数和指数，不是原动力学积分或对整个证明的自动认证。
