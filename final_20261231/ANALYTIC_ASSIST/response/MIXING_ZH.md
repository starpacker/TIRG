# 一条稳态路径已足够，任意初态的真实全态混合界

在同一原 M1，\(-.234\le\tau\le0\)，\(b_-=\max(-\tau,0)\)，\(V=R^3\)，\(D=1/V\)，采用物理时间。记 \(\rho\) 为真稳态，\(P_t\) 为转移，\(\Pi f=E_\rho f\)。令 \(\Psi(t)=\log^2(t)/\log(2+\log t)\)。有绝对常数 \(c,C>0\)，当 \(1\le t\le\min(1/b_-,V)\) 时，
\[
 \sup_y \left[D_{\rm KL}(P_{t+1}(y,\cdot)\|\rho)+D_{\rm KL}(\rho\|P_{t+1}(y,\cdot))\right]\le C V e^{-c\Psi(t)}.        \tag{1}
\]
这里的 KL 是全态端点混合量，不是时间反演信息。若
\[
 \log(1/b_-)/\sqrt{\log V\log(2+\log V)}\to\infty,                 \tag{2}
\]
则整个原 Markov 半群的 \(L^2(\rho)\) 混合半衰时间及全部归一化绝对积分相关时间具有同一个次幂上界。这个结论适用于任意初态的遗忘，比仅对稳态 Fourier 自相关的界更强。它不包含固定负质量，不标定 z 或 θ。

## 1. 同步差的初态一致性

使用 [同步差分](../tangent/SYNC_HARDY_ZH.md)、[逐块迭代](../tangent/BOOTSTRAP_ZH.md)、[可变阶常数](../tangent/UNIFORM_ORDER_ZH.md) 的结论和证明。构造 X 从真实稳态开始，Y 从任意确定初态 y 开始，随后共噪。只在逐块迭代第 4 节得到 \(m_2(t)\) 的不等式时采用此构造。所需的逐块负矩全在 X 的真实单边分布上，路径差能量中只出现 \(\|Xv\|^2\) 和差分四次项。解 \(m_2'\le C H^{-1}m_2-c_pm_2^{1+1/(p+1)}\) 的上界允许初值趋于无穷，完全独立于 y。前面的归纳常数仍由两条原稳态边缘的证明给出，不对任意 y 的边缘使用平移不变性。于是对所有充分大的 t，在上述时间窗内
\[
 \sup_y E\|X_t-Y_t^y\|^2\le C e^{-c\Psi(t)}.
\]
其余有界 t 由同步差 \(M'\le2b_- M-cM^2\) 直接给出，不能诉诸 Y 的稳态。

## 2. 一个单位末窗把同步差变成双向相对熵

固定任意两点 a,b。从 a 运行原过程 U，从 b 运行同噪过程 Z，Z 在 \(0\le s<1\) 的漂移另加 \(v_s=(U_s-Z_s)/(1-s)\)。在原差分逆度量 \(M_s=\langle U_s-Z_s,G^{-1}(U_s-Z_s)\rangle\)，\(G=I-.12 K\)，有
\[
 M_s'\le(2b_--2/(1-s))M_s,\quad M_s\le e^{2b_-s}(1-s)^2 M_0.
\]
故 \(\int_0^1\|v_s\|^2ds\le C\|a-b\|^2\) 逐路径成立，且 \(U_1=Z_1\)。原有限维局部解可先在 \([0,1-\varepsilon]\) 上构造，差有界且 U 非爆炸允许延至末端。对确定的 a,b，Novikov 条件由该确定预算直接保证。将 \(W_s+\sqrt{V/2}\int_0^s v_r dr\) 变为新测度下的 Brownian 后，Z 从 b 按原物理律演化。旧测度相对新测度的 KL 为 \((V/4)E\int\|v_s\|^2ds\)。投影到末端 Z 给
\[
 D_{\rm KL}(P_1(a,\cdot)\|P_1(b,\cdot))\le C V\|a-b\|^2.
\]
交换 a,b 亦然。只在已经证明的各点界上以 \((X_t,Y_t^y)\) 的耦合作平均，联合凸性即得 (1)。无需随机起点的全局指数矩。

## 3. 全态混合与长期时钟

由 (1) 和 Pinsker，
\[
 \|P_{t+1}-\Pi\|_{\infty\to\infty}\le C\sqrt V e^{-c\Psi(t)/2},\qquad
 \|P_{t+1}-\Pi\|_{1\to1}\le2 .
\]
插值即得 \(\|P_{t+1}-\Pi\|_{2\to2}\le C V^{1/4}e^{-c\Psi(t)/4}\)。令 \(t=\exp(A\sqrt{\log V\log(2+\log V)})\)。当 (2) 成立时，对每个固定 A 最终均合法。因为 \(\Psi(t)/\log V\to 2A^2\)，对每个所需逆幂，足够大的固定 A 都可使两项 KL 及二范数算子误差小于该逆幂。若要在**同一个**次幂时间得到超多项式小误差，可将 \(A\) 换成
\[
 A_V=\min\left\{(\log V)^{1/8},\sqrt{\log(1/b_-)/\sqrt{\log V\log(2+\log V)}}\right\}.
\]
此时 \(A_V\to\infty\)，\(\log t=o(\log V)\)，\(b_-t\to0\)，\(\Psi(t)/\log V\gtrsim A_V^2\to\infty\)。

为给出更紧的半高上界，以下只取足够大的**固定** A，使算子误差至多 1/2。固定 \(t_*=1+t\)，此后对所有时间 r，由半群性质和稳态收缩
\[
 \|P_r-\Pi\|_{2\to2}\le 2^{-\lfloor r/t_*\rfloor},\qquad
 \int_0^\infty |\operatorname{Corr}_\rho(f(X_r),f(X_0))|dr\le2t_*
\]
对每个非恒定 \(f\in L^2(\rho)\) 同时成立。这次取任意长时是对原半群复合，未将局部切向估计的时间条件外推。

同样有真实稳态 Poincaré。不要求可逆性，由 \(\operatorname{Var}(P_{t_*}f)\le\operatorname{Var}(f)/4\) 和稳态方差耗散恒等式，
\[
 (3/4)\operatorname{Var}_\rho f
 \le2D\int_0^{t_*} E_\rho\|\partial P_s f\|^2ds
 \le C D t_* E_\rho\|\partial f\|^2.
\]
末步用原正向切向增长 \(C e^{b_-s}\) 和 (2) 下 \(b_-t_*\le2\)。这给对称 Dirichlet 谱隙 \(\gtrsim1/t_*\)，没有给出尺寸无关常数。

## 4. 条件转移下的全自适应二范数

仍在 (2) 区域。将上面的固定 A 取到足够大，令终端时间 \(T=t_*\)。在 \([T-1,T]\)，固定任一初态 y 的 \(Y_s\) 与真 X 的同步差均方可取 \(O(V^{-4})\)，且逐路径 \(\|X_s-Y_s\|^2\le C\)。故每个物理点 r 有
\[
 \sup_{y,r,s} E_y|Y_s(r)|^4\le 8 E_\rho|X(r)|^4+ C N^2\sup_{y,s}E\|X_s-Y_s\|^4\le C .
\]
这里上确界限于最后单位窗，使用带限点值界和 X 的平移不变性。由此对[自适应估计](TRUE_ADAPTIVE_ZH.md)第 1 节的点值单位向量 \(a_r=d_r\)，存在统一固定 \(0<h\le 10^{-4}\)，使 \(Q_h\le 10^{-3}\) 对全部 y,r 成立。该短窗噪声重叠只用最后 h，不依赖起始点及整个 T 的长度。故对 \(z=Y_T(r)\)，\(G_h=h^{-1/2}\int_{T-h}^T d_r\cdot dW_s\) 有 \(E_y[G_h z]\ge\sqrt{h/2}\)。

对真实全向量自适应测试 \(U=u(Y_T,r)\)，记 \(m=E_y U\)。全段转移 Poincaré 常数取 \(C_T\le C T\)，由真实 \(b_- T\le2\) 和 [R104](https://github.com/starpacker/TIRG/blob/299830ae836ed6f5930f40aa8b8029b21427f1be/final_20261231/ROUND_104_TRUE_RANDOM_KILLING/REPORT_ZH.md) 第 2 节证明中保留 \(b_-\) 代替其最坏上限 .234 即得。直接对 \(G_h\) 乘积使用上面的四矩界，
\[
 \sqrt{h/2}|m|\le \sqrt{E_y z^2 U^2}
       +(3E_y z^4)^{1/4}\sqrt{\operatorname{Var}_y U},\qquad
 \operatorname{Var}_y U\le C T D E_y |\partial U|^2 .
\]
在 \(y\sim\rho\) 和空间 r 上积分，得到
\[
 E_\rho\|u\|^2\le C E_\rho\|Xu\|^2 + C T D E_\rho\|\partial u\|_{HS}^2.
\]
对所有实际全模自适应方向同时成立。这给出原 Bochner 切向二次型正杀灭修正 \(c/T\)，且在 (2) 中最终严格大于 \(b_-\)。该结论不能移到 \(\tau\to\tau_c<0\)，也不推出原固定负质量有无临界点。所有过程仅为解析耦合，不涉及实际新积分。
