# 原真实 M1 轨迹时间箭头的精确跨壳三角面积表示

非微扰、原有限 Fourier Galerkin actual active SDE，additive isotropic diffusion D，full original H=0 或同模型的确定物理 H 均可（H 仅 gradient）；不假设 Gaussian 或弱 drive，不改变相机. 结合 exact eigenshell clamped reversibility。这是 full entropy-production geometric decomposition，不是 observed camera KL theorem。

用实正交 Laplacian eigenbasis e_i，K_i eigenvalue，c_{ijk}=∫e_i e_j e_k real symmetric。原 active drift

    B_i=g ∫ e_i |∇φ|²
        =(g/2) Σ_{j,k}(K_j+K_k−K_i)c_{ijk} X_j X_k.

所有 indices ordered，保留全部实际 cutoff，允许重复（差为零的项自然消）。该恒等由空间 IBP 或 Laplacian product identity。将完整三腿对称 cubic gradient 抽出：

    Φ_sym(X)= (g/18) Σ_{i,j,k}(K_i+K_j+K_k)c_{ijk} X_i X_j X_k
             = (g/6) ∫φ² Kφ,
    ∂_i Φ_sym = (g/6) Σ_{j,k}(K_i+K_j+K_k)c_{ijk} X_j X_k.

剩余 1-form 可严格重写

    ω_cross = Σ_i (B_i−∂_iΦ_sym) dX_i
             = (g/3) Σ_{i,j,k} (K_j−K_i)c_{ijk} X_k
                          (X_j dX_i−X_i dX_j).

Proof: remaining coeff g/3(K_j+K_k−2K_i), use j↔k symmetry then antisym i↔j. This is ordered triad weighted oriented area, not independent terms' absolute dissipation. **若 K_i=K_j，that area coefficient exactly zero**; only cross-eigen-shell areas can contribute. At identical high K* clamped shell, cross-rest fixed paths can only enter through conditional potential endpoints; actual coupled rest changes these potentials and supplies intershell flux. No phase or Gaussian assumptions.

## Full path action and true entropy production

For stationary additive-noise overdamped actual dynamics full path P and time reversal Q, under standard finite-R path absolute continuity / Girsanov/Stratonovich conditions, entropy log likelihood

    Σ_T = log ρ(X_0)−logρ(X_T)+(1/D) ∫_0^T b(X)∘dX.

With b=−∇ E_pass+B and the exact split above,

    Σ_T=G(X_0)−G(X_T)+(1/D)∫_0^T ω_cross(X) (Stratonovich),
    G=logρ + E_pass/D − Φ_sym/D.

Stationarity cancels endpoint expectation, hence true full EPR rate
    σ=(1/(D T)) E_P∫ω_cross = (1/D) Eρ||v||².
Individual geometric areas can have either sign; only total nonnegative. This is the same true EPR as exact shell conditional Fisher decomposition, providing a dynamical rather than purely equal-time interpretation. No assertion about sign or dominance of individual triads, not remove coarse-couplings.

## Observed A/B movies: exact source, conditional filter still required

Original detector independent reversal-equivariant Gaussian noise and camera projection Y. Joint path+detector Q maps under reversal. By pushforward likelihood identity (no approximation),

    log(dP_Y/dQ_Y)(Y)=log E_Q[exp(Σ_T)|Y].

Thus actual camera time-arrow depends on conditional distribution of signed cross-shell areas **and boundary G**, not simply total EPR or the marginal shell Fisher sum. Weak odd score at equilibrium can be projected linearly, but actual fixed drive finite h needs conditional higher terms. Original A/B have same observed K shells; their distinction is spatial charge/triad closure and actual conditional coupling, not the shell coefficient count alone. True R3 single-box strict IA<IB unchanged. The representation makes the physical mathematical target explicit: show actual conditional cross-shell area propagation in b,c (especially neutral common pair) is dominated by physical Jp / calibration response, with critical scale normalization. Does not prove that target.

Pure equal-K shell clamped response exact reversible was established separately; active high thin shell nearly reversible comparator and local generated gradient shell mechanism are compatible. Full active conditional difference comes from other shell probability flux, and the physical high areas may still produce slow memory. No extra physics experiment or confirmation, Gate D NOT PASS.
