# Sharp high shell：Gaussian composite kernels 的真实空间 tightness；actual Gibbs 可去掉无关单场高带

继承实际条件 locality criterion。这里严格解决 sharp cutoff 的**Gaussian 对照**的相关核空间 tightness，不假设 true interacting Gibbs Wick；另给 exact 可用于 actual 的高带消元。没有修改物理 cutoff 或新增采样。

## 1. Gaussian covariance 本身无需 absolute L1

物理尺度 torus side∼R，high band α≤|k|/R≤1，safe stiffness q_k/R²≥c>0。设 r_R/R²→s、α 固定。normalized high field ψ=y/√R 的 covariance C_R(x)=R^-3 Σ_{k∈T} f(k/R)e^{i k·x/R}（Fourier 2π convention 只改变常数），f(p)=1/(9|p|²+s) on shell; 若 r_R/R² varies，用相应 f_R。需要 derivative-composite 时加入 bounded shell multiplier K_phys=9|p|² 得 C_R^{K}，双乘也类似。

所有这些 C_R 在物理 growing torus 的 L² norm 由 Parseval 给 R^-3 Σ |f_R(k/R)|²×固定常数，收敛到对应 continuum Fourier L² norm。Riemann sums 在任意 compact x 上一致收敛到 continuum transform（shell boundary 零测，integrand bounded, 同时有限相位 Lipschitz on compact）。故对任意 ε>0，先选固定物理 ball L 使 continuum L² tail 小，再令 R sufficiently large；total L² mass 和 compact integral converges，于是

    sup_large_R ||1_{dist(x,0)>L} C_R(x)||₂ →0  as L→∞.

C_R^K 等亦然。没有要求 bare C_R absolute L1（sharp shell 确实一般没有）；这是实际 finite-volume Gaussian 的 uniform spatial L² tightness，不能从 bare shell gap 单独迁移到 true nonGaussian。

## 2. 去掉 raw cubic 的高频 linear part，精确不影响任何低 source

任意实际 high field ψ 只有 T Fourier 支持，故对于 fixed low charge p, p∉T，

    Fourier_p(ψ³−α_R ψ)=Fourier_p(ψ³)

逐配置恒等。α_R 可选 Gaussian Wick 值 3EΓψ²，亦可选 true Gibbs variance 或任意物理常数。更一般任意 operator Γ_lin taking values in T 的 single-field contribution 都可从 cubic composite 去掉而不改所有 low p 的条件 response tensor。quadratic o=ψ K_phys ψ 与 z=ψ² 可 subtract constant（connected covariance/cumulants 不变）。因此证明 low locality 不必定价高频 linear piece 导致的 raw spatial cumulant absolute tails。在 actual Gibbs 可尝试正交投影去掉 single-field 部分，但 Wick normal-order 不保证真实 cumulant 自动衰减。

## 3. Gaussian relevant composite kernels 的 tight absolute L1

选 Gaussian normal ordered composites o=:ψKψ:, z=:ψ²:, c=:ψ³:. 这不改上节 low Fourier susceptibilities。Wick 规则精确给

* K2_R(x)=Cov(o(0),z(x)) 为有限和 C_R(x)·C_R^K(x)（或对应 symmetric multiplier）；
* K3_R(x,y)=cum(o(0),c(x),c(y)) 为有限和 C_R(x) C_R^K(y) C_R(x−y)²（以及 x,y 交换；其系数由 Wick multiplicity 固定，不随 R）。

第三式因三 Wick ranks 2,3,3，连接图边数唯一 n_{0x}=n_{0y}=1,n_{xy}=2。所有 covariance products 有 actual Gaussian weights；没有默认 true Gibbs 高低独立。

对 K2 的 L1 及 tail，用 Cauchy 和 L² tightness：
    ∫_{dist>L}|C_R C_R^K| ≤ ||1_tail C_R||₂ ||C_R^K||₂ →0.

对 K3，用 growing torus 上 convolution Young：
    ∫∫ |A(x) B(y) D(x−y)²| dxdy ≤ ||A||₂ ||B||₂ ||D||₂².
若 max(dist(x),dist(y))>L，拆成两个 tails，把 A 或 B 换为 tail，uniform tightness 同样趋零。这证明上一报告 §4 足够的 connected 2,3 composite spatial tight absolute L1 在 sharp-shell Gaussian 下成立，包括 o 的 K multiplier；实际低外部物理 momentum p/R→0 的 normalized Fourier tensors 因而 equicontinuous。这是 exact control of locality for the reference anchor, not thermodynamic-limit fit。

## 4. Actual remaining issue

真 quartic high conditional Gibbs 的同一 low composite normal-order subtraction仍然 algebraically合法，但真实 connected kernels 增加 non-Wick connected diagrams。High coefficient-space coercivity 可给 global quadratic/moment bounds，并非 growing torus covariance L² tightness（仅总 norm 有界不排除质量逃向距离 O(R)）。要迁移上节需要独立真实空间 cumulant tightness 或符号 Fourier equicontinuity；特别实际 conditional Poisson χ_rem 的 derivative tensors也需类似 locality。不能只凭 Gaussian proof 或高 gap宣称真物理 coefficient local，更不证明 actual Jp 主导。零采样，Gate D 未通过。
