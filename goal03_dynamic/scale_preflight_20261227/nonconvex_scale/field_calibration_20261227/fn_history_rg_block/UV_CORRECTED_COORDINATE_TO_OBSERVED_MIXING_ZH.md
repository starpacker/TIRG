# 高壳真实热正确子进入固定物理读出的独立 Jp 充分接口
真实原 continuous 3D family 的数学坐标 Z_k=X_k+g_R E_HH,k，E_HH 是物理高壳 thermal quadratic；未改变相机或增加真实读头。实际 camera 仍只观测 X_i+noise。沿用已证 actual direct generator 以及 bracket/time-corrector，不假定 Z 的 effective law 平衡或 Gaussian。

在同一个真实电影（五帧），令 U 为归一 corrected latent low coordinates Z，E 为同 frames 的 normalized admixture g_R E_HH（与 X 的 detector SNR 单位一致）。实际 latent X=U−E 精确；给 X 与 corrected U 用同一个数学 detector 噪声，令等先验 direction σ±，M 为 augmentation(U,E) 的真实正倒混合 law，w_aug=E[σ|U,E]。没有把 augmented observer 当成用户相机，只用于数学上界。对任意固定 characteristic test |ω|，detector noise 因子≤1，
    |exp(iω·X)−exp(iω·U)| pointwise ≤ |ω·E| ≤ ||ω|| ||E||.
更重要的是对实际 signed response
    |E_M σ(e^{iω·X}−e^{iω·U})|
        ≤ sqrt(E_M w_aug²) · ||ω|| · sqrt(E_M||E||²).
这是真正 finite-gap movie 全分辨率，非小 p Taylor；σ 的 conditional projection 不能用 full hidden path H (可能 O(1)) 代替。若 actual corrected low-coordinate/thermal augmented direction posterior H_aug=O(J_R² ξ^{o(1)})、independent physical energy matching 给 ||E||_2=p_R ξ^{o(1)}、且 corrected U 的相机 A signed response自身 O(J_R p_R ξ^{o(1)}) 或更小，则在 ||ω||≤polylog/subpower 的 retained modes 上 actual X 的 signed response 有目标上界 O(J_R p_R ξ^{o(1)}). 仍需相应 core/尾部与同预算 B 的下界。反之这三项任一不能从 pure coordinate equality 得到。
这里 p_R 必须由 actual physical thermal renormalization（mass/field response与 energy scaling）确定，而非以观测差 E 的大小定义所求指数；u=Z 是实际数学变换，不已证 magnetic primary。原 direct generator now shows actual high shell h≈g E_H with L² remainder O(R^-3/2)，bracket mean uniformly positive and raw thermal-current covariance, but actual corrected effective dynamics, thermal counterterms and other low physical sources仍未支付。若后者被严格证明，这条 noisy characteristic inequality 给从 independent p_R 到 observable Jp 的直接无展开桥梁。未添加任何实际物理观测/积分，Gate D 仍未通过。
