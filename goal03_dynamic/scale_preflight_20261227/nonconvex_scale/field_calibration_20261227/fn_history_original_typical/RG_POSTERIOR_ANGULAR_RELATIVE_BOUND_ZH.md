# 真实后验角向谱的相对截断：不需要典型区密度下界
2026-12-28。直接补齐 RG_ANGULAR_SECTOR_FINITE_MOVIE_ZH.md 的分母问题。结合独立协作者 main/boxes.md 的 Gaussian detector 导数界。原物理协议不变；无新积分、无确认集访问。

## 1. 真实方向后验的平方密度
实际白化读出 Y=Z+N，N 独立标准 Gaussian，d=30；标签 λ=±1 是方向或独立驱动符号。真实 m=E φ(y−Z)，D=E λφ(y−Z)，f=D/√m，H=∫|f|²=E[E(λ|Y)²]。m>0，不把它替换为 Gaussian。协作者已经逐阶利用 Hermite 条件 Jensen 得到任意整数 k≥1
  ||∇f||²₂ ≤ 8 d k³ H^(1−1/k).
其中 Gaussian variance convention 必须与噪声白化一致。这个 bound 不假定实际 latent Gaussian，也不需要任何 latent moment。

写 15 复坐标 y_j=r_j exp(iθ_j)，复坐标为两实白化维度；取完整 radial ball B_R={Σ r_j²≤R²}。每个角向切导数
  ∂_{θ_j} f=−y_{2j} ∂_{2j−1} f + y_{2j−1} ∂_{2j} f,
故逐点 Σ_j |∂_{θ_j} f|²≤R²||∇f||² 于 B_R。球径完全不依赖 θ，无 cutting boundary 导数。按角向 Fourier f_n(r)（归一 Haar），定义
  H_n(R)=(2π)^15 ∫_{Σr²≤R²} |f_n(r)|² ∏ r_j dr_j.
对 m,D,f 均成立原固定相机两维平移相位 invariance，故仅出现 A: (Σ_t n_a,Σ_t n_b,Σ_t n_c)=l(1,−2,1) 或 B: l(1,1,−1)，零 winding 仍允许。用实际 f 而非 D 展开，Parseval 直接给 **相对误差**：
  H− Σ_{||n||₂≤M} H_n(R)
  ≤ P(||Y||>R)+8 d k³ R² M^−2 H^(1−1/k).
这不出现 exp(R²) reciprocal-density factor，保留全部实际 denominator。球外由 |D|≤m 给费用≤P。若 H=0 则零；对任何目标阈值 H≥ξ^−N，取 k=ceil((N+1)lnξ) 与 M=ceil(R(1+lnξ)²)；第二项/H≤8de k³/(1+lnξ)^4=O(1/lnξ)，常数随 N 但不随实际 latent dimension 或 R。

## 2. 次幂角向复杂度与真正最大 sector
额外若实际白化过程满足每个固定 j 的矩 E||Y||^j=ξ^{o(1)}，沿对角取 R=ξ^{o(1)} 使球外 P≤ξ^−p 对任意固定 p 最终成立（在 n 阶取 j=n²，矩≤ξ^(1/n)，R=ξ^(1/n)；阈值依次定义）。在上述 finite power lower H≥ξ^−N 下，角向相对尾 o(H)，M=ξ^{o(1)}。固定原 geometry 对每个三模五帧 index 两个 independent integer constraints，保留至多 (2M+1)^13=ξ^{o(1)} 个谱方向。由正项 Parseval，
  max_n H_n(R) ≤ H ≤ (1+o(1))(2M+1)^13 max_n H_n(R).
令 S_X²=max_n H_{X,n}(R_X)，对 A、B direction、random-playback drive p 三个标签各自选容许的 R_X,M_X，则
  H_X=S_X² ξ^{o(1)},
  K_*²/(1+B_*)=(S_A/(S_p S_B))² ξ^{o(1)}
在协作者盒 theorem 的同一定义与条件下严格成立。它与 strongest box 等价层次但是真正的二维平移 charge sector；允许 strongest n 随尺度转移，未指定 m=1 或 quartic witness 饱和。重要地，之前对 D 的 absolute angular tail 只能限定 numerator，未能控制 denominator f；这里已经解决该数学价。

## 3. 剩余真实物理问题，不把谱约化当作 Gate D
每个 H_n 是整个实际径向 envelope 的 L²，依赖真实 m 与 D；角向截断不限制径向高阶，也不证明某一 winding 下界。要支付 S_A≤S_p S_B ξ^{o(1)} 以及反向物理 test，仍需真实 fixed-drive signed generator response 对 retained charge sectors 的统一界、独立 physical p_R 与原 3D critical matching。若不先证明白化各阶矩次幂/finite power lower，上述有限 R,M 数值不产生跨尺度结论。无新物理；Gate D NOT PASS。
