# 固定物理参数的真实 Gaussian 活动弱响应：两个去坐标冗余的能量匹配量
**范围：** 工程 Fourier 球、g_R²=3/(2500R)、a_k=9|k|²+m；被动 Gaussian OU，加真实形状的物理活动漂移 g P|∇φ|² 与均匀场反项。此处的 stationary tangent 是物理生成元变化，非纯坐标 λ、非 readout-only p；仍不是原真实 interacting stationary law，不获取物理轨迹或确认集。它给出新的 gauge-invariant 机制检查和实际 interacting 匹配目标。

## 1. 去掉均匀场 shift 的真实 stationary energy–spin overlap

在有限 R，被动 Gaussian 协方差 s_k=1/a_k。令 B_k=Σ_{p+q=k}c(p,q)X_pX_q，c=−9p·q，drift b=−aX+gB+H(g)e0。在 g=0 取 H=0，H'(0)=−Σ Kp/a_p，保证一阶均匀平均为零。物理 H 与 g 的弱响应这里只作数学 tangent；若没有真实有限 g 的稳态可积性，仍可在被动 Gaussian 的 Poisson 弱导数或稳定化的同 tangent family 定义，绝不假定裸 quadratic Gaussian drift 对任意 g 有全局不变律。

对 q+r+s=0，稳态三阶矩方程的一阶导数 C3 保留真实活动的三项 forcing；噪声项与均匀 mean 项在上述校准后精确抵消。Wick 给
 C3(q,r,s) = 2[ c(r,s)/(a_r a_s)+c(q,s)/(a_q a_s)+c(q,r)/(a_q a_r)]/(a_q+a_r+a_s)
 = [Ksum²−2ΣK_i²+m Ksum]/[a_q a_r a_s(a_q+a_r+a_s)].
因为 q+r+s=0，Heron 恒等式 Ksum²−2ΣK_i² =4·81|q×r|²≥0。m>0，故对任一不全为0的 triad 严格正（不必挑选特定符号或几何）。

对固定 k≠0，定义物理上固定的 **中心化 energy** E_−k=(1/2)[(φ−〈φ_0〉)²]_−k，C_k=∂g Cov(X_k,E_−k)|0。中心化使该 observable 在任意均匀场平移下不变；在已校准弱 response 中等于
 C_k=½ Σ_{p+q=−k} C3(k,p,q)>0.
V_k=Var(E_k)|g=0=½Σ 1/(a_p a_q)>0。For fixed k, high |p| 时 Heron numerator O(|p|²)（而不是 O(|p|⁴)），分母 Ω(|p|⁶)；两和均由 summable O(|p|^-4) 支配，在 R→∞ 有有限非零极限。因此定义**实际物理弱静态匹配诊断**
 p_stat,R = g_R C_k/V_k
 随 R^-1/2 精确缩放，并非从 coordinate Y=exp(gφ) 的裸 coefficient 直接推得。它是实际 Gaussian 活动 forcing 的 stationary skew（与 bare inverse 读出 −gφ²/2 的 sign 并不等价）。

在 R64，三个相机 shell k=(1,0,0),(1,1,0),(1,2,0) 的 p_stat/g≈.741673,.742170,.694440；正号并未随 UV cutoff 趋零。R≤12 exact rational、恒等式双计算；R16–64 deterministic float sums 仅显示收敛，解析正性和收敛由上式严格证明。此 p_stat 只是明确定义的静态 overlap proxy：要等同于相互作用 RG 的非冗余 p scaling field，仍需真正 [φ²] operator 匹配、竞争投影、动态 Jp/纯坐标 null 与 τ_R。

## 2. 另一个物理 response：空间质量调制与均匀 counterterm subtraction

考虑数学参数 η f_k 调制质量 m，保持同一物理 active g，用均匀零模校准对 m 的导数定义局部场反项 gη H1'(m)f_k。此处 f_k=e^(ik·x) 为 complex tangent，实 cosine/sine 线性组合相同，未改变任何冻结实际装置或观测。Gaussian covariance 对质量 modulation 的导数 −δ_(p+q,k)/(a_pa_q)。在 g=0 校准 mean=0，微扰 stationary mean equation 给
 ∂η ∂g E X_k|0 = D_R(k)/a_k,
 D_R(k)=Σ_p Kp/a_p² − Σ_{p+q=k} c(p,q)/(a_pa_q).
第一个 term 是 H1'(m)，作为均匀质量校准 subtraction；如果没有它，UV 发散的局部质量→场 mixing 会污染真正有限 k response。令 zero-extended F_p=3p/a_p (p∈W_R)，则
 **D_R(k)=½ Σ_{p∈Z³}|F_p−F_(p−k)|²**, 
严格正 iff k≠0。纯 coordinate deformation（保持物理质量/场不变）不会产生该参数响应。R≤12 两条独立 exact rational calculation 完全一致。

固定 k 非零，overlap region 内 difference square O(|p|^-4) 可求无截断极限。球边界外遗漏的一侧格点 p 位于半径 R−|k| 至 R，权重 |F_p|²~1/(9R²)。按 primitive lattice line v=k/gcd(k) 投影，每条非过短 line shift 少 gcd(k) 个 p；其二维 projection lattice covolume=1/|v|，圆盘数 π|v|R²+o(R²)，edge short-line 壳占 o(R²)。因此单侧缺失项趋 π|k|/9。另一侧对称，1/2 factor 抵消。因此
 D_R(k)→½Σ_{p∈Z³}|3p/a_p−3(p−k)/a_(p−k)|² + π|k|/9.
最后一项是实际 hard spherical Fourier cutoff 的微观 boundary term，不能错认成 universal energy operator coefficient。R64 三模 D≈.957807,1.606297,3.080865。实物 interacting 质量响应需用真实 Gibbs variational inverse/校准；no generic sign transfer claimed.

## 3. 真实相互作用模型的精确桥（目前待严格定价）

固定真实 even passive U(r,u)，A=−L_μ，B=β+H1e0（g 因子剥离）。采用 δ=μ^-1 div μB 的正散度，χ1=A^-1(−δ B)，真实物理 steady weak score。对任意真实 odd F 的响应
 ∂g E_g F|0 =〈B,∇A^-1 F〉=〈χ1,F〉.
对上述中心化 F_k=X_k E_−k，须包含校准均匀 mean 的导数（选择 H1 使该导数为0）。对质量 potential modulation M_f=½∫f φ²，u_k=A^-1 X_k，真实 mixed derivative
 〈H1' f,∇u_k〉−Cov_μ(M_f,B·∇u_k)−〈B,∇A^-1(∇M_f·∇u_k)〉.
均匀校准 H1' 从 k=0 约束定出，而非按非零 k 方向符号挑选。此三项是 non-Gaussian exact passive response；没有 Gaussian 正性自动传递。可由实际 signed primal-dual Poisson certificate，或真实 conditional H^-1 estimate 直接付款。若不通过，报告负结果，不能以本页 Gaussian result 宣称实际 Gate D 或 θ PASS。

**重要区别：** 此处两个 proxy 的物理变动/observable 固定，非单纯变量替换。它们为真正 p 的可见匹配提出必要的具体试验和计算，但 coupled noisy full-film Jp coefficient 仍需 actual 2-jet（包括所有 mixed generator、stationarity、detector terms）及真动态尺度。未新增物理运行。

复算 gaussian_physical_energy_matching.py / GAUSSIAN_PHYSICAL_ENERGY_MATCHING.json。

## 4. 弱 stationary tangent 的完整存在性负担：可稳定化而不改答案
裸 Gaussian drift 加 quadratic active 未证明所有 g 有真实稳态，因此不依赖形式 stationary differentiation。任意固定 R，取数学控制族
 b_g=−aX+g(B+H1e0)−g² C ||X||² X.
令 ||B(X)||≤C_B||X||²，选择 C>C_B²/a_min，Young 得 X·b_g≤−a_min||X||²/2 + O(g² H1²/a_min)。因而在 g 邻域存在 uniform radial Lyapunov、非爆炸、unique invariant 及各固定阶统一矩界。g→0 时 tightness + generator invariance + Gaussian 唯一性给 ρ_g→μ_G，统一更高矩确保任意 polynomial expectations 收敛。对任一 centered polynomial F，ψ=A_G^-1 F 是 polynomial，stationarity exact 给
 E_g F = g E_g[(B+H1e0)·∇ψ]−g² C E_g[||X||² X·∇ψ].
除 g 后取极限即上面所有 weak moment identities。对小 η 的正定 passive modulated matrix 同理，选择 C uniform 于 η 小邻域，先取 g 导数再 η 导数，矩与 Gaussian inverse analytic in η。这个真正 stationary mathematical control 的 stabilizer 是 O(g²)，不改第一弱 tangent，也不是原实际 interacting model 的替换。故 positivity 不以非法使用可能爆炸的有限驱动 OU 为前提；二阶真实 physical Jp 尚需原 drift 的实际分析。
