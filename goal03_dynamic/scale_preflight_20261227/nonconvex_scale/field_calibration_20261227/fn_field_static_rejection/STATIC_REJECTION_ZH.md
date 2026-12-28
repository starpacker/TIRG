# 原始 B 单边实际 accepted static T 加强证书

固定原有 frozen damped B witness；实际 Gibbs 目标、原始 MALA 物理模型与验收阈值未变。使用 source c=2.4 独立 Gaussian 比较，既有 exact signed density projection 给 μT 下界 .002429159405276051，CV≤.2265742731052907。新证据只加强 accepted static T，同一物理源；原 source c=1.8 的 gate derivative、cross 与四步传播/准备误差证书仍必须独立保留。

## 实际 loggate 全部项
设 X=x, Z=eta（独立 Gaussian，方差2h）, Y_l=(1−hQ)X+Z, d_l=Y_l−X, E=−h Pi(X³)/6, Y_t=Y_l+E。原 MALA loggate exact:
 ell = avg(X d_t³/12+d_t⁴/24) − h/4 (||G(Y_t)||²−||G(X)||²), G(Y)=QY+Pi(Y³)/6。
因此拆分:
- harmonic ref H=−h/4(||QY_l||²−||QX||²)；
- local quartic ref P=avg(X d_l³/12+d_l⁴/24)−h/12 avg(QY_l Y_l³−QX X³)；
- harmonic true shift first E1=+h²/12 avg(Q²Y_l X³)，由 Pi self-adjoint；
- harmonic true shift second H2=−h/4||QE||²；
- P 的实际 proposal mean shift S=P(X,Z+E)−P(X,Z)；
- sextic term V=−h/144 (||Pi(Y_t³)||²−||Pi(X³)||²)。
P4=P+E1。每项恰好收费一次；没有漏用 nonlinear G² cross，也不重计 E1。

## T-weighted Gaussian 证据
H 的精确 T²-weighted source/noise moment 通过此前 harmonic_rejection_T.py 的 diagonal quadratic tilt derivative 独立求值，c2.4: weighted Gaussian L2≤.0005022094619683209。条件 mean variance 1.7509907877543652e−8，η1 variance2.16394303293357e−7，η2 variance1.8310132519609608e−8。

P4/P 的 integrated Fourier quartic 权重从 exact integer numerator 求出；denominator 48*1000^5，源/噪声 246 possible indices，sorted quadruple momentum0（各 Fourier wavevector≤3，无13³ alias）。高次项 integer numerator、低次 Wick contraction 用 x87 long double，编译 -fno-fast-math -ffp-contract=off。P4 403526 raw terms、39128 lower contractions；低次 coefficient 累计 absolute mass guard1e−8，norm 与 block positive sum 再乘1+1e−8。long double≥64 significant bits IEEE nearest，理论 integer numerator abs<2^62，den exact 且正常 finite arithmetic；总加乘次数远低1e9，γ_(1e9)<5.5e−11，1e−8充分覆盖；Python interval 45–50 decimal digits，输入 decimal rational / nextafter outward。源 D=1−hQ 为原线性参考，不将 Gaussian source替换实际 Gibbs。

对任意 source/noise Wick tensor h_{e,m}，按 contraction 的 source index subset 的 momentum 聚块，block Frobenius squared≤对应 exact nonnegative coefficient mass，谱范数≤最大 block Frobenius。对于 symmetric tensor field T_d 和 P_{e,m}，r=0 利用 exact sym product norm combinatorics:
||sym(g⊗h)||²=1/C(d+e,d) Σ_j C(d,j)C(e,j)||g⊗_j h||²。
固定 noise/output 后成立，再对这些 index 求和。r≥1 用常规 Wick product formula 和 flattening block bound；按输出 source/noise chaos 合并只在同组 triangle，最终正交。Block mass partition 按所有 size-r subset / C(e,r) 分配，包含重复频率 multiplicity，由 ordered tensor 等价计数。独立 audit_block_tensor.py 对通用 symmetric tensors 及 repeated-mode block fractions 做完全 rational fixture，实际计数见 BLOCK_TENSOR_AUDIT.json。得到 ||T P4||₂≤.0001291725319743293；||T P||₂≤.0001090604234177684。

实际 local quartic mean shift S，用 η→η+E 的有限 Taylor（H≤4），直接作用在 T P 上（T 不含η）。E/√(2h)=其 source chaos g1/g3；各 flattening (r contracted source, outputη) block norm 界为
coef_g sqrt(max_p cs[g−r](p) Σ_{q:p−q∈K} cs[r](q)),
cs[j]为 exact variance spectrum 的 j 重 convolution。因为 output mode 是输入频率和、投影到 K，partition operator 两边同 momentum block，Frobenius 直接为上述 convolution product。逐 Taylor order 用 Wick derivative noise H、source contraction r、normalization sqrt((d+g−2r)!(H−1)!/(d!H!))；同 source/noise degree 合并、正交。完成1..4 orders：5.346626e−5、4.982720e−6、4.750497e−7、1.382726e−8，combined ||T S||₂≤5.880399186425123e−5。

Sextic V 直接分解成两个 projected cubic vectors U=Pi(Y_l³−X³), V0=Pi(Y_l³+X³)，参考差为〈U,V0〉。cube_wick.cpp exact raw cube numerators（den=1000³；integer abs≤1.2e10），合计1,605,600 raw/61,504 Wick lower calls，长双精度绝对 mass guard同上。先 T×U 用 source momentum block norm，再与 V0 contraction（包括 output Fourier vector）；V0 的 flattening 把 contracted source/noise subset 及 output index 做为输入，remaining momentum=output−sum(contracted) 决定 block。按每对 subset / C(e,r)C(m,b)分配 Frobenius mass；一般 Wick product factor source/noise 分开求，正交 output degree。得到 reference ||T V||₂≤.00011102173283472387。对 η shift E 再用同 tensor operator Taylor1..6，combined shift≤.00005444181324505518，整个实际 sextic norm≤.00014755792251992244（联合 degree 分组，不直接相加）。没有把 factorial loose factor当作实际误差。

H2: ||QE||²≤(h Qmax/6)² avg X^6（Qmax82）；Jensen 得 ||T H2||₂≤ h/4(h Qmax/6)² sqrt(Eν T² avg X^12)。weighted_scalar.py exact linear Gaussian MGF：对 T raw monomials 替代 x_i→centered x_i+t Cov(x_i,X(r))，Wick coefficient polynomial in t；正交 norm乘 exp(t²σ²/2)，导数到12阶。Ttranslation invariance, E T² moment exact。H2 norm≤1.2074304348971838e−6。

## 一侧 rejection 组装与 final refinement
β=1−exp(min(ell,0))≤(−ell)_+，Tβ≤T_+ (−ell)_+。将 H2 separate，ell0=H+P4+S+V。T_+=(T+|T|)/2，因此
 Eμ Tβ ≤ ρ||T ell0||₂/2 − Eμ(T ell0)/4 + ρ||T Eη ell0||₂/4 + ρ||T H2||₂,
 ρ=sqrt(1+CV²)。
所有 L2 均冻结 c2.4 Gaussian，真实μ transfer 仅 CV/ρ。signed_gate_mean.py exact source local Wick factor contraction得到 Eν T(H+P4)=−1.3745324680081157e−5；physical lower用 mean−CV×centered norm。其他实际 correction signed lower以条件 mean norm收费。此保守初始组装 ACCEPTED_T_CORRECTION.json 给 accepted T≥.0018676492561963732。

精细化1: conditional_cross.py exact rational Eν[T² A_h P4_cond] = +7.857214060738099e−10（条件 η积分后 source-only quartic）。不用 harmonic/P4 conditional triangle。使用 diagonal quadratic tilt exp(λ A_h)，协方差 s/(1−2λa s)，逐系数一阶 dual rational；source local product polarization 为22个 pure linear directions，shifted T² Wick norm 与 Gaussian linear MGF，再取 λ 一阶，constant determinant derivative exact。于是 conditional ref combined squared≤A_h²+P4_cond²+2 exact cross。ACCEPTED_T_CROSS.json 得 .001897222535297809。

精细化2: sextic signed ref mean 用相同 source/noise chaos 的 TU 与 V0 vector orthogonality，直接 Cauchy 每匹配组，|Eν T sextic_ref|≤4.227471056380791e−6；conditional norm ref≤4.289869920150404e−5，actual shift conditional norm≤5.361358609540569e−5。用 meanabs+CV ref conditional+ρ shift conditional 与旧ρ full conditional 竞争，不放宽。最终 ACCEPTED_T_FINAL.json:
- μT lower .002429159405276051；CV .2265742731052907
- weighted ell0 L2 upper .000778083418287502
- conditional mean norm upper .0003136921157878588
- signed actual ell0 mean lower −.00017562368615451864
- H2 weighted L2 upper .0000012074304348971838
- actual rejection Eμ[T β] upper .000524457393438583
- **actual accepted static T lower .0019047020118374688**（较旧 .00162649 明显提高，超过预期 .0019）。
这是严格原始实际 one-edge static term，仅此，不虚张为真实四步传播、48步准备或Gate D PASS。零物理采集、零Git写入。
