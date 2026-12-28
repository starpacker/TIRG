# 真实有限驱动稳态密度的 cubic/quadratic tail asymptotic：严格比较原理
原实际 3D finite Fourier Galerkin（固定 R, g,H,u>0,r；真实 continuous stationary ρ），不替换模型、不采样。前轮已构造真实 quartic gradient transport χ3,χ2，但只用作 reference 以避开 entropy mgf 发散。这里进一步用 stationary elliptic **有号 sub/supersolution** 严格证明它们确实控制真实 ρ 的 log tail；不依赖未知实际 LSI 或 Gaussian approximation。

## 1. 构造精确真实 tail potential
U=U2+U4，U4=u/24∫φ⁴>0, G=∇U4，b=−∇U+B2+H e0（B2 原 g²-degree quadratic active, div B2=0）。沿真实有限维 quartic gradient flow 的已证明 homogeneous potentials:
 G·∇χ3=B2·G, 
 G·∇χ2=−(B2−∇χ3)·∇χ3.
χ3 degree3 odd, χ2 degree2 even；其 C² on annuli 和 growth/derivative bounds 由前轮 transport 及 χ2 archive 证明。可在 compact 内采用任意光滑 splice，外部精确 V=U−χ3−χ2（H 若放进 U 的1次项也不改变以下主阶）。令 t=||X||。实际 stationary adjoint
 L* exp(−V)/exp(−V) = |∇V|²+b·∇V−ΔV−div b.
设 v0=b+∇V=B2+H−∇χ3−∇χ2，首项是 v0·∇V。degree5 coefficient 由 χ3 transport 精确消去，degree4 coefficient 由 χ2 transport 精确消去；其余 ≤C0 t³ (t≥1)。div B2=0，−ΔV−div b=Δχ3+Δχ2=O(t+1)。故
 |r_V|:=|L*e^(−V)/e^(−V)| ≤C0 t³
外部统一方向（finite R 的 C0 可能很大）。

## 2. 严格 sub/supersolutions 与 Kato 比较（无需已知 ρ tail ratio）
取 C>0 足够大；令 h_fast=exp[−V−Ct], h_slow=exp[−V+Ct] 外部（内部正光滑 extension）。精确
 L*e^(−V∓Ct)/e^(−V∓Ct)
   =r_V ± C (2∇V+b)·(X/t)+C²∓ C(N−1)/t.
关键 radial term (2∇V+b)·X/t=G·X/t+O(t²)≥(u/6)t³+O(t²)，Euler 和 Jensen U4≥u t⁴/24。因而存在 finite t0 使
 L* h_fast>0,  L* h_slow<0  (t≥t0).
quartic coercivity 保证两 barrier 均有所有矩。

严格比较不需要预设 ρ/h_slow 在 ∞ 有界（否则可能循环论证）。ρ 已证 finite-dimensional smooth positive stationary 且各 polynomial moments finite。选 A>0 使 ρ≤A h_slow 在 t≤t0；设 f=ρ−A h_slow。f_+=0 on compact inner region。Kato/convex positive part 的 distributional inequality
 L* f_+ ≥ 1_{f>0} L* f = −A 1_{f>0} L* h_slow ≥0
globally（扩散正，drift 和零阶 divergence 项 commute with positive part；可用 smooth convex approximants）。积分取 compact cutoff ψ_M≥0 趋1，
 〈L*f_+,ψ_M〉=∫ f_+ Lψ_M →0,
因 f_+≤ρ、真实 drift polynomial、ρ polynomial moments 全有限；cutoff 回到0的 ∇/Δ 均衰减。由于 L*f_+ 是正 distribution，Fatou 给其恒0。若 f>0 任一区域则右边 strict >0 矛盾。因此 ρ≤A h_slow everywhere。下界同理选 a>0 使 a h_fast≤ρ on t≤t0，f=a h_fast−ρ；f_+≤a h_fast 也具有 integrable polynomial moments，strict subsolution 方向同样排除 f>0。常数 a,A 从实际 compact density positivity existence 得出，无需数值读取。

结论是真 actual steady density **严格 asymptotic sandwich**
 a exp(−U+χ3+χ2−Ct) ≤ρ(X)≤A exp(−U+χ3+χ2+Ct) (t≥t0)
亦即
 **logρ(X)=−U(X)+χ3(X)+χ2(X)+O(||X||)**，
uniform directions at fixed Fourier cutoff。不是把 reference 当 true density，而是由真 stationary elliptic PDE 证明真实 tail 的 degree4/3/2 系数。原 sign-flipped active drive 下 χ3 翻 sign, χ2 不变（实际 H 仅低阶）；因此实际 parity asymmetry tail 的奇 cubic 结构确实由原 physical transport 决定，而非只是一种任意坐标 p。

## 3. 有用但尚不是 critical exponent
该结论比前轮 χ3/χ2 的 reference entropy mgf 可行性更强；它可作为真正 density bound 的外域锚，或者 Laplace conditional tails 的严格初始步骤。常数随 N,R 可能非常大；它没有给 compact ratio 的数值，也不证明典型 low mode 的 conditional Jp 或真实 uniform R limit。要用作 actual Gate D，仍需真实中央 signed probability response/实际 projection 与动态尺度；在 A symmetry 中，单纯 cubic tail odd contribution也可因 camera parity 消去，必须保留 quadratic/混合项。

证明采用 elementary Kato cutoff，无新增物理运行。Gate D NOT PASS。
