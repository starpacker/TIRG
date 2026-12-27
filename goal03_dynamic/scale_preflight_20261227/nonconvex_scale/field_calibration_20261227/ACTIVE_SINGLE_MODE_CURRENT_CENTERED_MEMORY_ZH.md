# 真实单 Fourier 模瞬时边缘 current 恒为零：临界低频的有符号记忆反馈分解

衔接 05893d8 与协作方实际 hidden-force floor/全电影中频结果。原始总漂移二矩不能无界外推。本轮利用实际三维主动场的空间平移及空间反演（不是时间反演、不是假定可逆），证明单模 low-marginal generator 的 skew block **精确为零**，再将单模临界响应的全部正反差写成真正的 hidden memory，消去原本出现的两项大的对称 gradient block。给出一个 filtered conditional-centered drift 的定量充分条件，而非把 raw B/D 衰减当作假设。没有新物理轨迹。

## 1. 真实 nonzero Fourier 模的瞬时投影 current 为零

实际 stationary physical diffusion \(L_\pm=-\mathscr H\pm A\), \(A=v\cdot\nabla\), \(\nabla\cdot(\rho v)=0\)。固定任意非零波矢 p 的两实 quadratures \(x=(c_p,s_p)\in\mathbb R²\)，\(\Pi_p F=E[F|x]\)；\(j_p(x)=E[v_{p,\mathrm{real}}|x]\)。物理模型 b 与真实 ρ 在空间平移及反演 \(r\mapsto-r\) 下协变；常量均匀外场 H 和 g|∇φ|² 都保持这些空间对称，不要求 field-sign symmetry 或 detailed balance。

平移沿 p 给 x 的任意相位旋转，故 π_p radial，j_p SO(2)-equivariant，写成
\(j_p(x)=a(|x|)x+b(|x|)Jx\)。空间反演将 (c,s)→(c,−s)，使旋转切向变号，而径向系数不变。因此 b(r)=0。将全态 stationary conservation 用任意仅依赖 x 的 test 测试，得 \(\operatorname{div}_x(\pi_p j_p)=0\)。径向形式给 \(\partial_r[r²\pi_p(r)a(r)]=0\)；零点/无穷处无概率源，以径向紧支 test 加截止（有限 current 二矩与归一性）得常数为0。故
\[
\boxed{j_p(x)\equiv0,\qquad
E[v_p\mid x_p]=0,\qquad \Pi_p A\Pi_p=0.}
\]
后一式在真实低变量 test 的 form sense 下成立。直接后果：单模瞬时边缘 drift \(m_p=E[b_p|x_p]=D\nabla\log\pi_p\) 是真正 **reversible** 的边缘 generator（仅瞬时 projected operator，不声称单模路径为 Markov）。
 
具体到 A/B：任意两腿 q_i,q_j 线性独立，可独立调相，joint π 的相位均匀；全空间反演同时翻转两相位，两个角向边缘 current 系数依赖 radii 而被奇偶性强制为零。两径向分量则仍可循环。三腿只剩两个独立平移，径向三个和 unique closure ψ；真实 joint angular current 可依赖 ψ 并在 ψ→−ψ 下为奇。A 的 ψ=θ1+2θ2+θ3，B 的 ψ=−θ1+θ2+θ3（四阶 vs 三阶）。这与实际三模 sign-mix 条件 lower 相容，但本定理不排除任意单模/双模**记忆型**时间箭头。

对更复杂历史，若条件 sigma-field 只含实际某一模的当前复坐标及所有其它模的径向历史（和本模径向史），同一相位旋转/反演仍固定这些额外 radial histories，故该条件 current 的**角向**分量也为零；径向则不一定零，因为条件历史后不再有边缘 stationary conservation。若只给所有模 radii histories，则任意 nonzero-charge current 条件均值为零（全局平移固定条件）。不能将此结论错误推广到真实相位全记录。

## 2. 真正的临界 inverse-spectrum source 处于单模 algebra 的补空间

对该模白化线性 h_i，\(Ah_i\) 是 current 实坐标乘常数，故 \(\Pi_p Ah_i=0\)。在真实 \(\mathscr H\) 的 Dirichlet form 中，
\[
\|(\lambda+\mathscr H)^{-1/2}Ah_i\|²
=\sup_f \{2\langle Ah_i,(I-\Pi_p)f\rangle-\lambda\|f\|²-\mathcal E(f)\}.
\]
相同 Fourier charge sector 内可以限制 test（真实空间平移与生成元交换）。**无需再支付可由单 Fourier mode 本身解释的任何慢变量函数**。但是补空间里仍有其他 critical modes 及总荷等于 p 的复合场，不能假设存在统一 microscopic spectral gap。若某实际 charge-restricted conditional Poincaré 估计 \(\|Q_p f\|²\le C_{\rm hid}(\lambda\|f\|²+\mathcal E(f))\) 得证，则上端≤\(C_{\rm hid}\|Ah_i\|²\)，其中 C_hid 必须从实际物理模型证明。坐标静态漂移总二矩的隐藏谱底不会直接否定这个 current-specific inverse spectrum 估计。

## 3. 有符号 Schur memory 的 exact centered-drift 因子分解

对真实单模 test algebra 的 form blocks（若用 unbounded blocks，先在共同核心有限秩 Galerkin test 子空间上成立，取真实 form-resolvent 收敛极限时再延拓），记 P=Π_p，Q=I−P，H=\mathscr H，\(H_{QP}=QHP\)，\(B=Q L_+P\) 为**实际正向 centered drift** block。这里 B 不是新模拟器或整个 raw drift；对一模光滑 F(x)，
\[
B F=Q[(b_{p,L}\cdot\nabla_x F)+D\Delta_x F]
=(b_{p,L}-m_p(x))\cdot\nabla_x F .
\]
Diffusion 部分纯低可知、精确消去。由 A skew 及 PAP=0，
\[
L_{+,PP}=L_{-,PP}=-H_{PP},\quad
L_{+,QP}=B,\quad L_{+,PQ}=-2H_{PQ}-B^*,\quad
L_{-,QP}=-2H_{QP}-B,\quad L_{-,PQ}=B^* .
\]
因此真实 single-mode effective memory \(M_\pm=L_{\pm,PQ}R_{Q,\pm}L_{\pm,QP}\)，其中 \(R_{Q,\pm}=(\lambda+QHQ\mp QAQ)^{-1}\)，λ>0，正反 adjoint。逐项保留符号：
\[
M_+=-(2H_{PQ}+B^*)R_{Q,+}B,\qquad M_-=M_+^*.
\]
\[
\boxed{M_+-M_-=
-2(H_{PQ}R_{Q,+}B-B^*R_{Q,-}H_{QP})
-B^*(R_{Q,+}-R_{Q,-})B.}
\]
这**精确消去 H×H 项**，同号或绝对值估计不会保留这一抵消。低 compressed resolvent 是 \(P(\lambda-L_\pm)^{-1}P=[G_P-M_\pm]^{-1}\)， \(G_P=\lambda+H_{PP}\)。因为 direct PAP=0，正反差全来自上述实际 memory；不是证明单模 movie reversible。

## 4. 一个直接临界频率可检验的充分条件

设 \(G_Q=\lambda+H_{QQ}\)，
\[
C_H=G_Q^{-1/2}H_{QP}G_P^{-1/2},\quad
C_B=G_Q^{-1/2}B G_P^{-1/2},\quad
T=G_Q^{1/2}R_{Q,+}G_Q^{1/2}.
\]
由 full G=λ+H 正二次型的 Schur positivity，||C_H||≤1；实际 skew-adjoint energy 给 ||T||≤1。于是 normalized memory
\[
N_+=G_P^{-1/2}M_+G_P^{-1/2}=-(2C_H^*+C_B^*)T C_B,
\]
\[
\|N_+-N_+^*\|\le4c+2c²,\quad\|N_+\|\le2c+c²,\quad c=\|C_B\|.
\]
若 c<√2−1，normalized Schur 逆存在，得到真正的低投影 resolvent signed bound
\[
\boxed{
\|G_P^{1/2}P[(\lambda-L_+)^{-1}-(\lambda-L_-)^{-1}]P G_P^{1/2}\|
\le\frac{4c+2c²}{(1-2c-c²)^2}.}
\]
因此 **不是 raw B 或 raw v 的大小，而是真实 conditional-centered drift block 在 hidden reversible inverse metric 中的 transfer c** 会决定单模 effective memory 的这一充分条件。在 λ∼κ^-z 的真正临界频带，若证明 actual direction-restricted c=O(κ^-ε)，则消掉 ordinary clock 的低投影 sign response。全代数 operator norm 条件可能过强，实际 camera bounded polynomial directions 可以直接用上述 bilinear memory expression，保留 cross signs。互为转置使得 M 的对称大背景本身不构成箭头。协作方 hidden force floor 并不能推出 c 大或小：raw variance 是无频权的，而 c 是真正的 H_Q^-1 filtered centered force，不是已知的 temporal noise spectrum；二者不可混同。该条件现在未被证明。

## 5. 负对照和范围

- 在两组实二维标准正态变量 x,z，u=|x|²/2,w=|z|²/2，构造 joint radial current \(j_x=(1-w)x/2,\ j_z=-(1-u)z/2\)。其 Gaussian divergence-free：流函数为 \(u w e^{-(u+w)}\) 的偏导，整体 current 非零，但 E[j_x|x]=E[j_z|z]=0；两个角向皆零。这排除从单模零 current 推到双模或全态零 current。
- 隐藏旋转 OU 用两个相同 O(2) quadrature blocks x,z，drift \(b=(-d x+\omega z,-d z-\omega x)\)，归一化 Gaussian stationary。E[v_x|x]=0，full micro current 非零，单模观测全部时间协方差 \(e^{-d|t|}\cos(\omega t)I_2\)，真实 Gaussian 单模 path reversible。说明非零 hidden memory amplitude 仍不必给时间箭头，必须取 signed difference。
- 150 个确定性正 H/skew A 矩阵精确 Schur 与 centered drift skew factorization：max error 1.11e−14/7.99e−15；100 个满足 c<.205 的 rank-two 正规化反馈反例/校验无上界违例。纯代数验证，零物理轨迹。

下一步目标是 actual camera 的 **joint radial/relative-phase cut** (PAP 不再全零) 的定向 memory 差；对 pure phase pair flux 本节 selection 仍有用。单模 current theorem 本身不能作 θ 系数或通过 Gate D。正如协作方 hidden-force floor 强调，必须研究 true predicted irreversible flow 与有符号静态/动态 feedback，不再次投入 raw drift 二阶重复采样。无新 R6/确认集。
