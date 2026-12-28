# B 冻结单边 MH：真实 quintic mean shift 与 W correction 的严格上界

在同一原线性高斯参考源 x~N((K+1.8)^−1)，设 W_t=W_l+W_1+W_q（真实 drift 对 W 的线性／二次修正）、M_l=(1−hQ)x、E=−h Pi(x³)/6、M_t=M_l+E，eta 独立 N(0,2hI)，y_l=M_l+eta、y_t=M_t+eta。真实 quintic 函数 Q(y)=−h/24 <Pi(F y²),Pi(y³)>。这里直接控制 Q(y_t)−Q(y_l) 的完整差，不只 B3；因此与单独参考主项/B3 的求和不会漏掉 B1 变化。所有规范原始物理模型，不使用测量/模拟数据。

## W1/Wq 与 reference B3
已有 QUINTIC_SPATIAL_MGF_ZH.md 证明 W_l×B3_reference L2≤2.100338093737425e−5。
对 W_1/W_q correction，先保留 source spatial Abar=avg F²[M⁴+14vM²+19v²]、Bbar=avg[(M³+3dM)^2+27v(M²+d)^2+162v² M²+162v³]。Hölder 给 h/24*||Wcorr||4 sqrt(||Abar||4||Bbar||4)。通过 2→4 vector/scalar Mehler，||Abar||4²≤Σ3^j||Abar_j||²；形式交叉 covariance rho=3 的两 source copy Gaussian Wick polynomial（不需要它为正定真实联合分布）正等于该和。两点 F² M^powers 用 λ²μ² 的 Gaussian quadratic + linear MGF。log determinant 的展开 Σ 2^(k−1)/k tr((ΣD)^k)，k≤4；log linear 项 Σ2^(k−1) lᵀΣ DΣ...DΣl，逐 copy path 乘 rho 的次数；保持 λ,μ 各≤2、t,u 各≤4，余下基准 Gaussian moment Isserlis。84 lag orbit 与参考完全相同；矩阵乘积用复杂数 ball，MAT_EPS=1e−10 盖住长度≤123 的常规 IEEE binary64 复杂乘加的累积误差（γ_(8*123+16)≤2e−12），加上输入 radius、非负 matrix propagation 和绝对次正规守卫1e−290；每次正和乘以1+MAT_EPS。独立 rho=0 4例精确 factorization（mean A741.827333855757、mean B421.3577463151601）通过；B 用 exact rational Fourier convolution 独立复核6,279,919.899686789，ball 包住。得到 Abar L4≤6298.755544588604、Bbar L4≤2505.976836588663。W1 已有 guarded Wick chaos，向上读取各 variance，再 Mehler 得 W1 L4≤5.339749795879183e−5；得到 W1×B3≤8.839456626e−6。Wq 的 Fourier δ=−h/6 (3 vx x_k + :x³:_k) 分解，1/3 chaos variance exact rational；vector Mehler 2→12，x_r 适用 proper complex Gaussian 的 E|x_r|^12=6! s_r^6（triad 无零模），Hölder 对三项 product、全 triad absolute sum 给 Wq L4≤2.8507721535958877e−5，Wq×B3≤4.71918681e−6。W1 认证仍继承独立 W1 原生证明，未在这里冒称复算其 C++ guard。

## 真实 y-shift
把 A_t B_t−A_l B_l 分解成 (A_t−A_l) B_t + A_l(B_t−B_l)，A=Pi(F y²), B=Pi(y³)，用 conditional eta vector Mehler 后丢掉 Pi（均 L2 contraction）。设 v=2hNmode, U=M_l(r)², V=M_l(s)², L²=h² Nmode/36 * R，R=avg X^6。由于 projection kernel 的 Euclidean norm=sqrt(Nmode)，逐样本 |E|²≤L²。令 δ=1/10：
- A_diff² 的 Mehler factor ≤ avg F² L²[4(1+δ)U+(1+1/δ)L²+12v]；
- B_t² factor ≤ avg [T³+33v T²+225v² T+189v³]，T=(1+δ)V+(1+1/δ)L²；
- A_l² factor ≤ avg F²[U²+14vU+19v²]；
- B_diff² factor ≤ avg L²[S²+27v(4(1+δ)V+(1+1/δ)L²)+162v²]，S=(3+1.5δ)V+(1+1.5/δ)L²+3v。
各 polynomial coefficient 非负（没有通过符号 cancellation 隐藏误差），由 Young2ab≤δa²+b²/δ 逐项推出。

### 对 R^p 的严格积分乘法算子
Q 是任何含源/独立 proposal1 的高斯 polynomial，degree≤m，parity m。需 E[Q² R^p]，把 R^p 展成 p 个 spatial 平均的 X(r)^6，依次乘 X(r)^3 到 Q。设 Gaussian Hilbert frame f_r 的 ||f_r||²=vx，λ_j 是 avg_r f_r^{⊗j}⊗f_r^{⊗j} 的最大特征值。非零 spectrum 为 discrete covariance power kernel C_x(r−s)^j 的 Fourier spectrum，故 λ_j 是 exact rational s(k) 的 j 次 circular convolution max，j≤3，λ_0=1。Wick expansion X(r)^3=:X(r)^3:+3vx X(r)。对 Q_d=I_d(g)，Wick degree k∈{1,3} 的 r 次 contraction 项，a=k−r,b=d−r，product formula coefficient c=r! C(k,r) C(d,r)。对 symmetric tensor product，exact identity：
||sym(f^{⊗a}⊗g_b)||² = 1/C(a+b,a) Σ_{j≤min(a,b)} C(a,j) C(b,j) ||f||^{2(a−j)} ||g_b⊗_j f^{⊗j}||².
独立 rational 2D tensor fixture 检查 35（全通过）。故 spatial integrated norm of contraction contribution ≤ ||Q_d||₂ times sqrt(c² a! b!/d! Σ_j C(a,j)C(b,j) vx^(a−j) λ_(r+j))，再乘 k1 的3vx 或 k3 的1。对各 output chaos degree 分组，triangle only within degree，再由 orthogonality 得小的正矩阵 T。T∥² 上界从 iv sqrt upward 的 exact rational matrix U≥T entrywise，取 UᵀU，任意正向量 q（浮点 eig 只提出）经 exact rational max_i(Gq)_i/q_i 上界 Perron spectral radius。于是 E Q²R^p ≤ (∏_{j=0}^{p−1}K_{m+3j}²) E Q²。没有整体稀疏高阶系数枚举，也无实值 x tail 截断，operator bound 适用于含 proposal noise 的 Q。

### 结果
Q=W_l F M_l(r)^a M_l(s)^b 的 base E Q² 由参考精确 MGF 同样的 12 个 monomial 计算（a≤2,b≤3）；保留所有 upper endpoints，对上述 positive polynomial 逐项乘 K²。这给 W_l AdBt 6.306366420e−6 + AlBd 7.095838924e−6。
对 W1/Wq，Q 用其 respective degree 5/7 (parity preserved)；base E Q² ≤ ||Wcorr||4² ||avg F² M^(2a)||4 ||avg M^(2b)||4。新的 spatial_monomial_L4.py 在同一二点形式 rho3 MGF 只收 diag monomial 0,2,4 powers，无任何 candidate 变化；A0/2/4 上界9.918504384/120.705462178/5966.557895282，B0/2/4/6 exact Fourier Mehler 上界1.000000001/4.357631589/78.233446177/3153.553998694。各自 K tensor bound 再严格求和：
- W1 AdBt≤1.869728123e−6 + AlBd≤2.574700068e−6
- Wq AdBt≤1.311919230e−6 + AlBd≤1.753869959e−6
三路全部真实 drift correction 的完整 quintic difference **合计 L2 ≤2.091243e−5**。另 B3 reference 三项 W_l、W1、Wq 上界分别 2.100339e−5、8.839457e−6、4.719187e−6。以上为独立 one-edge Gaussian remainder ingredients，不推断四-step preparation 或 across-scale Gate D/PASS。没有新物理 acquisition/Git write。
