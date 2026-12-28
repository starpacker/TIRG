# R3 h=.001 实际非线性均值移动的局部余项：分项严格 Gaussian L2 上界

范围：R3 原冻结 one-edge local witness，源 Gaussian precision K+1.8，123 Fourier modes；η1/η2 独立方差2h。不是新物理、不是全 Gate D，不改变阈值或确认集。源参考 m=(1−hQ)x，e=−hΠx³/6，真实 m+e。用 W0/W1/Wq 分别表示线性proposal、一次/二次e移位。P_ref 有本轮 signed B1；ΔP 在此仅指 **非 bilocal/quintic** 的原 local5 与 harmonic 均值替换。上游 P/W1 guarded coefficient 假设必须兑现；下游 mpmath iv 50 digits，有理参数/卷积与逐度上界。所有分项可保守相加或在总Hermite度上正交结合。没有将诊断抽样代替上界。

## Wq × signed B1 reference P 
e=e1+e3，e1_k=−(h/2)Σs x_k，e3_k=−(h/6):x³:_k。E|e3_k|²=h²/6 Σ_{p+q+r=k}s_p s_q s_r；原grid13和支持±3使三次卷积无alias。Wq=−Σ C_l avg_tri x_l e_p e_q。
对复 Gaussian chaos3，∥e3∥4≤93^(1/4)∥e3∥2（Wick 乘积公式的 r=0,1,2,3 平方因子20、54、18、1）。Nelson 4→p给 ∥e3∥p≤93^(1/4)((p−1)/3)^(3/2)∥e3∥2。对 P 的分阶范数先按 ((p−1)/3)^(d/2) 缩放，然后用乘积公式按输出总度合并得 L4 上界，得 Lp 上界。每条triad非零mode可用 exact circular-Gaussian absolute moments。固定四类Holder指数，逐项向上舍入：
e1e1 2.500224e−7；e1e3 9.859608e−7；e3e1 8.213772e−7；e3e3 5.740762e−6；总 **7.798122e−6**。见 mh_weak_B_gate_Wquadratic_directed.py / MH_WEAK_B_GATE_WQUADRATIC_DIRECTED.json，含依赖低/高 P guard SHA。

## ΔP e 的完整展开
令 y=m+η2，δ=y−x。局部（非 quintic）差为
<f, yδe/2 + (x/4+δ/2)e² +e³/6>
−h/2<Q²f,e>−h/12<Qf,3y²e+3ye²+e³>
−h/4<f,(2ye+e²)Qy+(y+e)²Qe>。
不含任何 B1 或 bilocal quintic 移位。一次 e 的 η2 chaos1/2 与 source-only 常数（raw degree5/7）互异，以下严格分开。

### 二次/三次e的W0、所有e的W1/Wq、一次e的η2二阶
归一化 e/σ 的g阶卷积 tensor 把一个噪声idx替换为g个源idx。对 r 个源contraction，把 tensor flatten 为 residual source vs input noise+contracted source；频率守恒使每个block rank1，exact squared norm 等于两边的平方weights sum之积。A[g,r] 的数值在 tail JSON，最大均严格有理卷积与sqrt。对 (d,H) 的source/η2 Hermite系数范数，替换贡献上界
H*r! C(d,r) C(g,r) sqrt((d+g−2r)!(H−1)!/(d!H!)) A[g,r] ||P_{d,H}||₂。
迭代时除Taylor次数阶乘；g=1,3；W0/W1乘积只在共源维度用 Wick乘积 r! C(d,g) 的标准binomial contraction因子（实际代码为 C(d,r)C(g,r)），独立proposal noise1/noise2按不同度正交。W0 orders2/3+W1 all 的联合总度表给 **8.302062e−6**（比分项三角10.809e−6紧）；Wq×ΔP 全部阶通过前节Holder方法给 <0.874e−6（单列整体范数）；W0×FIRST η2非零二阶 **4.254906e−6**，有独立总度表。脚本 mh_weak_B_gate_Pshift_tail_directed.py / MH_WEAK_B_GATE_PSHIFT_TAIL_DIRECTED.json。W0×FIRST source 和 η1 不计入此 tail。旧全一阶loose数字保留不用于组合。
 
### 一次e的η1 chaos
F=f(x), M=ml, X=x(field)。a1=F e(M−X/2)−h/2[QF eM+F eQM+F M Qe]，b1=−h/2 F M e；conditional η1 norm等于 σ∥Πa1+QΠb1∥₂。Π contractive，Q norm82，W0 translation invariant（逐triad全mode sum=0，代码assert），故 spatial average 可由每个point同一范数上界。W0×F/QF 用精确Wick cross (各525672 contributions，float absolute mass guard1e−6, exact rational coefficients validated unit roundoff, all nonzero terms normal)；e×(M−X/2), e×M, e×QM, Qe×M 的 raw 0/2/4 chaos norms 以非负系数平方和直接枚举，visible/hidden 分开。e1M 的常数係数 −h/2 S ΣsL；degree2係数 −h S(L_i+L_j)/4−h/2 Σ_r s_rL_r 1_{i+j+r∈S}，degree4係数 −h/24 Σ_{四个p}L_p 1_{other3∈S}，Qe的版本在 e参与的mode乘Q。全L>=0、无取消；IEEE long double minst64 digits, round-nearest, ≤C(126,4)<1.1e7 positive adds，u≤2^-64，gamma远小于1e−8 guard，额外1e−6 readback。visible和hidden 乘积公式各独立收缩后合并总度。L2 **7.604257e−6**，逐总度 rational table。WF、EM、directed scripts and JSON (MH_WEAK_B_GATE_PSHIFT_ETA1_DIRECTED.json) 保存。无source mean/η2 duplication。

### 一次e的 deterministic raw D7
局部 P5 原始式的 η-linear coefficient (η出现恰一次、无η内部收缩) 是确定性四源阶函数，替换 η→e 后得 raw D7；不含 harmonic/η contraction所生成的 D5。复用已审计原 local5 integer expansion，仅加 popcount(mask)==1，15,768,534 exact-int contributions、2,301,392 raw distinct、source contractions lower degree3 3514/degree1 1；inversion symmetry / int128 guard / long-double IEEE同旧审计。将源Tensor拆为 W0 依赖的visible集合与其他hidden集合，把e flatten的r个contraction进一步拆 r_v,r_h，频率block rank1，同理 exact s convolutions; tensor coefficient含 C(g,g_v)。原source/oneη norm分 visible/hidden，W0只依赖visible（assert），因此其 Wick multiplication 只在visible共源施加组合因子，hidden/η1独立维度正交。L2 **2.842646e−5**；有理逐总度 bounds 在 MH_WEAK_B_GATE_PSHIFT_D7_DIRECTED.json；脚本 mh_weak_B_gate_Pshift_D7_split.cpp / mh_weak_B_gate_Pshift_D7_directed.py，guarded coefficient JSON MH_WEAK_B_GATE_PSHIFT_D7_SPLIT.json。all-source粗界6.025e−5保留但不用于组合。

上游所有IEEE guard均条件于原精确冻结R3 mode/Triad/P_ref定义及已有W1审计。本证明不支付 bilocal quintic真实移位、原 W1×P_ref、W0×D5 mean（owner独立计算）；这些必需另合并，不能据此宣布全Gate PASS。
