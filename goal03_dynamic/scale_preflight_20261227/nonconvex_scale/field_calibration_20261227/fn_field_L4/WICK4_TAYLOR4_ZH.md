# 冻结 B 原始 MH：严格 Gibbs 密度 CV 的四阶矩提高

范围：原始离散 MH、同一物理 Gibbs target；仅 Gaussian density comparator、static T 和已有严格 one-edge 证明的重算。不添加真实物理数据、没有新采买/模拟，不推断真实四步传播、48步准备、跨尺度 Gate D 或 Phase04。

## 精确四阶矩
取 123 个原始 Fourier 模态，精度 K+c，s_k=(K_k+c)^−1，C(r)=Σ s_k e^{ik·r}。现有 mh_weak_B_short_time_refine.py centered exponent L=b∫:x²:−u/24 ∫:x⁴:，E L=0；旧二阶和三阶矩保持不变。E L⁴ 用 4 个 labelled Wick vertex，每顶点次数2或4，无自边；每 multigraph 边重 n_ij 满足该顶点次数，Wick 组合数 ∏d_i!/∏n_ij!。枚举 93 labelled networks（含2阶顶点数4,3,2,1,0分别6,12,36,24,15），在 24 顶点置换下合并13类。每原始顶点最多4条 Fourier 边，坐标频率绝对值≤3，因此守恒求和绝对值≤12，13³ periodic DFT 与连续 torus 积分无 alias。

- 若有缺边 (i,j)，固定另外两顶点 k,l 的差 r，分别积分 i,j，得到 C(r)^n_kl F_ab(r)F_cd(r)，其中 F_ab = C^a*C^b，统一 normalized circular convolution。Fourier 中谱只逐项乘。
- 完全图每顶点至少3度，只能全4阶；额外边为 perfect matching。所有3种 matching 同构，取根0、匹配点 r，a_r(s)=C(s) C(r−s)，积分为 avg_r C(r)^2 Σ_k A_r(k) A_r(−k) S_2(k)，S_2 是 C² Fourier 谱、A_r 为 a_r 谱。利用全 signed-permutation symmetry，84 个 lag reps 覆盖全部2197格，multiplicity 精确。每 r 仅一次 inverse DFT，不做多重实空间积分。
- 对每个有理 c，把 s 精确通分为 int n_k / D。每个 graph 的分子为非负 Fourier edge frequency assignment 之和，严格界≤(Σn)^#edges。用 61-bit 内若干 pairwise coprime 模数（p≡1 mod13），13th primitive root separable integer DFT；Python/C++由直接 modular root/orthogonality 检查及 N inverse 单独验证，不依赖浮点 FFT。C++ 128-bit 每个长度13的乘加和<2^126，单次 modular reduce，没有溢出。CRT 累计模数严格超 (Σn)^8，重建唯一非负精确分子；额外独立模数检验所有 graph，且直接验证每 graph 的非负上界。49 个 c=1.2..6.0（0.1 间隔）完整证书，全部通过 E(∫:x²:)^4=12(Σs²)²+48Σs⁴ 的独立 chi-square cumulant identity。另3个低秩抽象精确 Fourier fixture，直接 meet-in-middle 穷举 edge assignment 对比13类网络，共39/39；最初测试只含单轴频率，暴露不满足84-lag symmetry 的前提，已更换全轴等权 orbit。实际 (K+c)^−1 的 signed-permutation symmetry 已在每 reference 独立 Fraction exact assert，不存在此问题。
- C++ DFT 仅计算 exact residues，不用物理数据。WICK4_EXACT.json 保留每个 c，每图有理值、组合权重、重建模数及独立核验模数；复现 g++ -O3 -std=c++17 wick4_modular.cpp -o wick4_modular; python wick4_exact.py $(seq 1.2 0.1 6.0)。

## Taylor 密度 upper/lower
沿用旧 Gaussian reference 转换，target precision a、reference c、order u=1或2，A=(c+(u−1)a−u)/2, b=A−u m/4, d=A m−u m²/8, m=Σs。L≤M=6 max(A,0)²/u−d 由 Jensen quartic 得到。任意有理中心 t，Z=L−t，第一至四阶矩由 E L=0 与已知 E L²,³,⁴ binomial exact。由于四阶 remainder 为正，e^Z≥1+Z+Z²/2+Z³/6；另一方面
 e^Z≤1+Z+Z²/2+Z³/6+κ4(M−t) Z⁴,
 κ4(q)=(exp(q)−1−q−q²/2−q³/6)/q⁴（q=0时1/24）。
这是因为 Taylor integral remainder κ4(z)=1/6∫_0^1 (1−s)^3 exp(sz)ds 单调增加。乘原 e^d determinant factor 与 e^t，得到独立 directed 下／上界；取固定有理 t∈[-2,2]步长0.1、49参考 c 中最紧者；取原二阶 upper 竞争，不丢旧合法界。所有 exp/sqrt 用 mpmath.iv 45 decimal digits；浮点仅择优，最后端点 nextafter outward。target1.3..3.5共23个。原旧 comparator 在 target1.8复算 CV .6733533415798196 相同。

## 数值证明结论
对冻结既有高阶 remainder 对应 source c=1.8，normalizer 下界 .9037998246297136 保持，二阶 weight 上界 1.1872196400581498→.9174661906880276，CV 上界 .6733533415798196→.35095609119620813。ref upper 改为3.5，Taylor 中心−.2。finite-damped static polynomial 未接受前下界.001195517→.0021928061761673527。新独立最佳 static comparison c2.3下界.0024027854242053446；最佳 CV c2.5为.22380084163239422。绝不能把 c1.8 冻结余项界直接迁移到这些参考；但同一个实际 Gibbs static T 的独立 Gaussian 比较可使用最紧 bound。

保留原 rejection 总上界.0664526566644，ma=1−rmax。严格 accepted T≥ma μ_T−σ_T sqrt(1+CV²−ma²）。采用原 exact finite-weight Wick m,var，可得 c1.8 accepted T 下界.001508774516717561；跨 comparator 独立最佳 c2.3下界.0016264908610172453。recombine 原 source c1.8 的 same-noise signed reference、独立 L2余项全部原值不动，仅将 CV 变紧、T 采用独立最好的严格证书；原 cross .0003610415149 不放宽。新 one-edge J/h严格下界 **.001018779629233476**（此前 .000058854098971299576），约17.3倍，J下界1.018779629233476e−6。reference gate lower−.0001145368842903049，physical remainder charge≤.0001321328325934638。只证明原始真实 one-edge frozen witness 更强符号裕度，非四步或Gate D PASS。
