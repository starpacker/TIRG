# 物理 Jp 与 pure J² 的 exact Schur residual RG（不重定义 physical p）

继承 exact covariance-split information flow。在真实 passive common source law（非 Gaussian）和同一个 observed coarse-graining path，令 u1(t)=B_JJ,t, u2(t)=B_Jp,t 为已分别物理定义/校准的 even movie leading score coefficients，二者随同一个 actual normalized heat-ratio equation。定义 Gram 矩阵 G_ij(t)=E_{γ_L m0_t} u_i u_j；D_ij=E(∇u_i)^T Q ∇u_j.

精确 polarization identity:

    G′=−D,     D PSD.

Thus full source Gram decreases in Loewner sense. No implication that either ratio decreases. If G22>0, define mathematical diagnostic α=G12/G22, residual 𝓡=G11−G12²/G22=E(u1−αu2)². α 仅用于描述 conditional source-space projection，不改 independently defined physical p_R 或用 IA/IB 反向选择 source。Envelope derivative (∂α term zero by orthogonality):

    𝓡′=−E |∇(u1−αu2)|_Q² = −𝒟_res,
    α′=− E[(∇u1−α∇u2)^T Q∇u2]/G22,
    |α′|² ≤ 𝒟_res D22/G22².

When 𝓡>0,

    d log(𝓡/G22)/dt=−𝒟_res/𝓡+D22/G22.

因此 **pure J² 中无法由独立 physical Jp score 解释的 observed 部分** 随 coarse graining 的 absolute energy 必然单调降低；但其相对于 physical p 的比率取决于各自 normalized directional loss。This is stronger than separate static inequalities, and explains why a small 𝓡 at one scale does not establish a relative exponent.

实际两项 leading movie amplitudes scale J_R² u1 and J_R p_R u2; their squared norm ratio exactly

    (J_R/p_R)² [α²+𝓡/G22].

若 RG gives J_R decays slower, to prove desired “J² not stronger” must price both α term and residual relative energy at specified camera/critical family; even if residual→0, α might not. These are precise observer-space sufficient conditions without redefining p or touching gate. Full fixed drive needs Taylor/remnant control, weak DQM and real source scale; no physical sampling or Gate D pass.
