# 原 R3 A 可见四腿的实际多方向静态源与曲率
原 H=0 r=u=1,g=.02,R3，123 modes，原 A camera a=(1,0,0),b=(1,1,0),c=(1,2,0)，四腿 H=(a,c,−b,−b)，原 h=.004；原连续稳态密度 g4 与已验证 signed inverse 条件。无新物理采样、确认或校准盒转移；不重建 band。
## 静态 singleton
定义 f_i=X_{k_i}, g_i=∏other3 X。由于没有反向腿，∇f_i·∇g_i=0，且积分分部给 J_i=Re μ[g_i B_{k_i}]=Re μ[g_i v_{k_i}]。写 D_i=B_i+q_i f_i，λ=Σq_i。真实平稳 μL∏f_i=0 ⇒ J_i=Re μ[D_i g_i−(q_i/λ)Σ_j D_j g_j]。第 −b 单腿只计一次；精确源层面 J_a+2J_{−b}+J_c=0。从真实全 Fourier drift 构建全部 1668 union orbit rows（≤6阶），包括隐藏模式、Wick收缩。直接源-aware用原同一个已验证 7959 矩阵（未重建），三新 RHS、direct signed cross、八个 exact M actions；旧 baseline error² 回代验证；父 signed support 算法按三维输入改维数，向外严格价格。g4 center (−1.61254e−6,−2.43752e−6,+6.48757e−6)。Raw source-aware interval：
Ja [−8.1170156735e−5,+7.7634812260e−5]；J−b [−5.5382173188e−5,+5.0114838375e−5]；Jc [−9.8500224099e−5,+.00011263708717]。此前原 C 的重型受保护 interval [3.10216630e−6,10.55972094e−6] 仍有效且强得多。独立使用该正区间，有限网格 r 对 σ J_i+r J_c 做 source-aware support，减去 rJ_c 最坏端，得到 Ja[−7.5668740524e−5,+7.2228805684e−5], J−b[−4.0329204917e−5,+3.5203876629e−5]，仍未分别排零。可严谨证明至少一条 Ja 或 J−b 负（总和 −Jc<0），不可猜测哪条或将三条当独立。原 source variance largest12只占Ja约30%、J−b约34.5%，没有继续堆大控制。 
## 三个实际单腿曲率严格排零
令 F_i(t)=Re μ[g_iP_t f_i−f_iP_tg_i]，F_i(0)=0,F_i′(0)=2J_i。精确 ODE:
(∂+q_i)(∂+λ−q_i)F_i(t)=S_i(t)=Re μ[G_i^- P_t D_i−D_i^- P_t G_i]，G_i=Σ_{j≠i}D_j∏_{l≠i,j}f_l，逆向 drift差 D^-=D−2v（无 Itô contraction，因为其他腿可重复同向但非相反）。K_i(t)=(exp(−q_i t)−exp(−(λ−q_i)t))/(λ−2q_i)；相等率取 t exp(−q_i t)。F_i(h)=2J_iK_i(h)+∫₀^h K_i(h−s)S_i(s)ds。
另 stationary IBP F_i″(0)=2Re μ[∇f_i·∇Lg_i−∇g_i·∇Lf_i]。由于 g_i 不含 −k_i，Hessian g_i 的项在 ∇f_i 方向严格0；被动 Jacobian 对称消去。主动二次 Fourier curl给
F_i″(0)=4g Σ_{j≠i}(K_i−K_j) Re μ[X_{k_i+k_j}∏_{l≠i,j}X_{k_l}].
三个实际同刻三腿（e=(0,1,0)）T1=Re μ[X_{2b}bar b²]，T2=Re μ[X_{−e}X_c bar b]，T3=Re μ[X_e X_a bar b]。每个使用 exact L0-inverse + 五个按 Gaussian residual variance 排名的通用 generator 控制，系数有理并精确回代。g4 原有号中心和 radius 价格：
T1[−3.718563485913e−5,−6.503170086255e−6]；T2[−7.528315788110e−5,−2.933899753659e−5]；T3[−.000288804685666,−.000081726134281]。
三曲率组合在同一源范上先带符号合并，再付一次原 density radius，而不是分别宽端相加：
F_a″(0)=4g[−36 T1−18 T2]∈[+7.76394999232e−5,+.000198840162121]；
F_{−b}″(0)=4g[9 T2−27 T3]∈[+.00014516600557,+.000579852613612]；
F_c″(0)=4g[36 T1+54 T3]∈[−.001318489772602,−.000408027127807]。
严格三种实际曲率有号，F_a″+2F_{−b}″+F_c″=0 为代数恒等式。不把曲率当作 h=.004 的均值；仍需静态 a,b 单腿 J_i 排零及真实 S_i(t) 运输费，或提取取消线性项的实际 finite-lag 差分，不得用短时截断替代严格原帧距。此结果是可见多腿方向的结构证据，不是独立 KL 项，不改变原 IA/IB、指数或 Gate D。
