# E 等边三模的相互作用恢复一阶方向响应：精确 gu 选择定则与有限 lag

**适用范围。** 原 M1 连续 Fourier active generator 的 Gaussian 参考联合扰动（g,u→0，固定 cutoff 和 m>0）。E 是同三复数 channels、同帧/噪声预算的理论对照；不替换冻相机，不打开确认集，不购新物理数据，不授权 Phase04。结果排除 E 受几何等壳/三元组置换对称性保护的整个 g¹ 可见 score 消失；不单凭有限阶系数宣称 Wilson–Fisher 非微扰 amplitude 或动态指数。

## 1. 原三次 witness 的保护并不延伸到五次

令 E 的三腿 q1=(1,1,0),q2=(-1,0,1),q3=(0,-1,-1)，和0、K_i=18，Gaussian λ_i=m+18。原 Gaussian active drift 系数 c_k=(Kq+Kl−Kk)/2；中性三元组 weighted gradient projection 减去 cbar=Σλc/Σλ，得到 A0 solenoidal。可见 E 三腿全等长，全部纯可见 quadratic A0 mode 系数0。全实际相互作用若保持 S3，原三次瞬时 witness 仍恒等0。简单三次 witness 的 gu t² 项亦取消：写 V 为 reversible quartic perturbation，⟨Vh,A0f⟩−⟨A0h,Vf⟩=T_ijk+T_ikj−T_jik−T_kij=0 by full S3。不因此推广成任意历史/高次 witness。

另选同一三复数通道上的 f=X_{−q1}，h=:X_{q1}² X_{q2} X_{q3}:=raw X_{q1}² X_{q2} X_{q3}（无内部反向 mode 对，Gaussian Wick=raw）。这是跨两帧五次 moment；在实际实观测中取 real/imag parity real 组合，不增加通道。独立 centered circular complex noise 不改变对应 raw product expectation（同一复数通道重复平方，pseudo-covariance为0）；非 circular 但已知噪声 moments 时可用已有 calibration deconvolution polynomial。没有降低 SNR。

## 2. 精确 projected ug current

Actual passive quartic perturbation U4=avg φ⁴/24，V=−∇U4·∇；写为 Gaussian Wick quartic 加 quadratic mass shift及常数。参考点 μ_u=ν(1−u(U4−EνU4))+O(u²)，一阶 g stationary solenoidal current A_u=B−∇χ_u。已证明 E_hidden A0=0。对非零可见 Fourier mode，u 导数
  D_v=−E_hidden[A0 U4]
与可见梯度项 −∇_v E_hidden χ1 相差，后者由 projected stationarity 唯一确定；故 projected current coefficient 就是 D_v 的 Gaussian solenoidal projection。Quadratic mass shift 不产生该 conditional nonzero-mode term：两个 hidden contractions 强制 output zero；一个 hidden/visible contraction 不满足 momentum 守恒。任意 r(u)=m+O(u) 的线性 Gaussian mass 调整亦不给 E 首个 gu witness，因为整个 Gaussian visible g projection 对任意 m 恒0。

隐藏 Wick 配对：
- A0含1 hidden, U4对应1 hidden+3 visible Wick slots：4 个 ordered hidden 位置，因子 s_h/6；A0 的可见线性与3次 Wick product 给 degree4 及 degree2。
- A0含2 hidden, U4对应2 hidden+2 visible：4×3 个 hidden matching，因子 s_q s_l/2，degree2。
- 纯 visible A0=0，其他 hidden contractions 由 normal ordering 消失。

Cartesian Fourier field reality，covector k 为物理 component−k，Gaussian weighted divergence of Wick vector word 是 −λ_k times append X_k。以 inverse OU eigen sum λ 解唯一有限 polynomial scalar Poisson，减去 gradient，即严格 solenoidal。R2/3/4/5 direct rational enumeration：degree2 全取消、留下 24 个 degree4 current monomials；R≥3 结果完全相同。独立 R2 (33 modes, 543 nonzero momentum quartic words, 48 hidden matching terms) 与 R3 (123 modes, 25491 quartic words, 270 matches) 对 full ordered quartic/normal product、gradient signs 和 finite-lag spectral contraction 完全 exact equal。未ใช้ Gaussian QMC 或原物理样本。

更强闭式：对上面 f/h，R≥3 时 selected projected vector coefficient
  C(m)=432(m+48)/[5(m+12)(m+30)(m+36)] >0   (m>0).
Gaussian Wick pairing D(m)=2 C(m)/(m+18)^4（重复 q1 两次）。只需一 hidden 的 q=k−v，v 为可见同壳腿，v_sol*s_q=(Kq−18)/(Kq+36+3m)；两 ordered A0 slots给 factor−1/3。各 degree4 covector 投影因全部 visible λ 相同，直接减对应 degree5 scalar trace 的 multiplicity/5。完整 symbolic exact 归并见 E_UG_SYMBOLIC.json。

在 frozen Gaussian m=2.9078145815721927，D=2.4118137694772194e−6。故 direction cross-moment Δ(t)=E[h P_t f−f P_t h] 在 t→0 的 gu coefficient slope 2D>0；对于实际 real witness，利用 inversion symmetry 可取实分量之和（一定至少一个非零）。这只表明 pertubative g-onset restored，不替代实际有限 u,g 门。

## 3. 固定 finite lag 的 exact Gaussian Duhamel coefficient

令 a=λ=m+18,b=4λ。对 u 导数的 stationary weak-g Duhamel，同一方向 sign consistent with Δ(t)：
  2[D K(a,b;t) + Σ_ω (N_ω−M_ω) H(a,ω,b;t)]
其中 K=∫₀ᵗ exp(−a s−b(t−s)) ds，H 为三指数的正 simplex convolution（任意 rates 对称）；M_ω=⟨A0 h,Π_ω V f⟩_ν，N_ω=⟨Π_ω V h,A0 f⟩_ν。A0 antisymmetric under ν，因此右 V f contribution 带负号。D 来自上一节 stationary measure+current correction；旧 Gaussian f/h eigenfunction 保持 exact。

Vf d3 仅与 A0h d3 配对：后者 quadratic A0 × h derivative 三次 Wick product 的 one cross contraction。A0f d2 仅与 Vh d2 配对：后者 cubic V × h derivative 三次 Wick product 的 two cross contractions。其余 degree orthogonal。线性质量 shift 与纯可见 A0 orthogonality 为零。R≥3 时 exact memory spectrum:
- ω1=2m+18, +72/[(m+12)(m+18)^3]
- ω2=2m+72, −144/[(m+18)^3(m+30)]
- ω3=3m+108,+72/[(m+18)^3(m+36)].
另一3m+54项 exact zero。

H positive 且随 intermediate ω 单调下降；0<m≤6 时正 coefficient1≥|negative coefficient2| 且 ω1<ω2，另第三项正，因此对**任意 t>0** memory sum非负，D K严格正。实际冻参考质量满足 m≤6，故全 gu coefficient 严格正所有 finite lag。四个指定 lag 的 directed 60-digit interval 见 E_FINITE_LAG_UG.json。R≥3，t=.004：
- stationary/current term: 1.5695340855978404e−8 至 1.569534085597841e−8
- hidden propagation term: 3.5396456491513017e−9 至 3.5396456491513025e−9
- total direction gu coefficient: [1.9234986505129708e−8, 1.9234986505129715e−8].
这是 exact leading perturbative coefficient（不是 μ_{u*} 或 finite g movie KL 数值）。

## 4. 真正 all-history symmetry protected class 与 δ 区别

若选中的 Fourier k_j 每个整数 neutral relation Σ n_j k_j=0 都满足Σ n_j even，则字符 k_j↦−1 在其整数生成格 well-defined，借 Smith normal form/torus character extension 可扩展为物理平移 t。field inversion X→−X 与该平移组合，逐点固定所有相机通道，同时 g→−g，保留 arbitrary quartic u、空间对称 cutoff 和 detector noise；完整正向及反向观测路径分布均为 g 的偶函数。因此全部 g¹ direction score 严格0，非仅某一 moment。相同三复 channels 等壳对照如 (1,1,0),(1,-1,0),(1,0,1)（第一坐标皆 odd，π e_x 平移）。

但这个保护改变 allowed drive order m（m≥2），并非同 m 的新 δ。E 存在 odd neutral relation q1+q2+q3=0，故上述对称变换不可能；本五次证据具体表明 full g¹ 确会在 u*g 恢复。仍然可能有非扰动固定点 accidental zero 或额外 RG irrelevant operator，但**不能仅用等壳 E 的 Gaussian 一阶零点或 S3 cubic zero 证明新的指数**。下一步应寻找同 allowed m、非零 fixed-point leading score 下真正的 projected amplitude 幂，或另一个结构能只消去 fixed-point leading eigenoperator 却保留相同 m 的 irrelevant correction；本结果不虚构这个未完成证明。

复算：python e_projected_ug.py; python e_finite_lag_ug.py; python e_ug_symbolic.py; python e_ug_independent_audit.py; python e_ug_independent_audit_R3.py。
