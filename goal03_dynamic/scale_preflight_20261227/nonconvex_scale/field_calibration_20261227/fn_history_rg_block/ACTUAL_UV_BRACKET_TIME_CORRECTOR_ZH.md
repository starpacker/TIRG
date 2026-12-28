# 真实 UV bracket 的第二个时间正确子：动力学快线性项严格集中到确定量
承接 actual high thermal corrector h_HH≈g_R E_HH 与修正低模 Z_k=X_k+g_R E_HH,k；实际 stationary R-family physical parameter pack and radial moments EZ^m≤C_m R^m. 不用 Gaussian stationary 替换。原 fixed low k, fractional high cut ηR. 这里把真实高噪声 bracket 的**快线性**部分精确积分，不宣称完整 bracket 集中。

## 1. 对角真实高壳功率：actual stationary generator Ward equation
写 I={q∈U_R:k−q∈U_R}，Z_I=Σ_{q∈I}|X_q|²。因实场 |X_q|²=|X_-q|²，用 a_q=(1_I(q)+1_I(-q))/2 对称权，Z_I=Σ a_q S_q，S_q=|X_q|²。定义真实数学权列 A_I=Σ a_q S_q/K_q。高壳 K_q≥9η²R²。实际 complex normalization 的 generator 给
 L S_q=2−2(K_q+r) S_q−(u/3) Re(barX_q C_q)+2g Re(barX_q U_q)
(C=Pφ³,U=P|∇φ|², high q 的均匀 H 无项)。对全部 q 加权，
 L A_I=2 Σ(a_q/K_q)−2 Z_I−2 r A_I−(u/3) C_I+2g U_I,
 C_I=Σ(a_q/K_q) Re(barX_q C_q), U_I=Σ(a_q/K_q) Re(barX_q U_q).
**真正时间积分 exact**
 g² ∫_0^t Z_I ds =
   t g² Σ(a_q/K_q)
   − (g²/2)[A_I(X_t)−A_I(X_0)−M_A(t)]
   − g² r ∫ A_I ds −(g²u/6)∫ C_I ds + g³∫ U_I ds.
其中 M_A=√2 ∫∇A_I·dW，是同实际 interacting path 上的 martingale。该式支付 corrected thermal noise bracket 中的 g² Z_I（实/复总 bracket 按2Γ convention 乘2），不是把 physical path 变成 OU。

## 2. 线性快项的真实定量价格
|A_I|≤Z/(9η²R²), ∥∇A_I∥≤2√Z/(9η²R²) （以 real Fourier norm，a symmetric）。g_R²∼R^-1 与真实径向矩给固定 t 的 g² boundary L² O(R^-2); g² M_A 的 Doob squared-sup O(R^-5)（固定 engineering T），不依赖 mode independence。注意 boundary 在固定时刻 L²，若要全路径 sup 另需 Z 的实际 supremum 矩，不偷换。
固定 low k，I 与 ηR 到 R 的 shell 只差 O(R²) 格点边界且 1/K=O(R^-2)；Riemann sum 真 deterministic
  g_R² Σ(a_q/K_q) → π(1−η)/1875.
因此 **快 kinetic 的真实贡献**在 time-integrated bracket 内收敛到该确定项，连同 vanishing boundary/martingale；无需证明高模空间协方差独立。但完整 bracket 还含三个明确的 mass / quartic / active weighted correction。r_R 可为−O(R²)，u_R=R/3，不能略去。恰恰需要实际物理 counterterm/energy matching、相对 concentration 与 signed parity cancellation。先前真 mean bracket lower/upper只给非退化 O(1)，此式是一个更强的 time-dependent 分解，不把 residual 单独指定为时间箭头。

## 3. 非对角与角向低 charge：没有确定 diffusion constant
任意固定 k,l 的 high thermal bracket 中，∇E_H,k·∇E_H,l = Σ_{p∈H,k−p∈H,l+p∈H} X_{k-p}X_{l+p}。对 charge c=k+l≠0，整理为对称高腿集合的 S_J(c)=Σ_{p+q=c} w_p X_pX_q（允许对称半权）。取 A_J(c)=Σ w_p X_pX_q/(K_p+K_q+2m)（固定 m>0）。L0/实际 b 的线性 −K 部分产生 −S_J，质量差、quartic、active 以实际 polynomial 插入出现；扩散常数为0，因为 p+q≠0。与上节同样，g²A_J 的 actual boundary L² O(R^-2)、martingale O(R^-5/2)；**没有 deterministic diagonally white 项**。剩余 nonlinear/counterterm 的低 charge time integral 决定 angular bracket fluctuation 是否消失。真实平移仅给 mean0，不给 fluctuation scaling。此式可作为统一 time-aspect 的检验，而非从旧 unordered moments 推断真实 concentration。

以上仅使用实际 radial moments 和 exact local generator，给高噪声快动力学的真实可分离部分。原 3D fixed-drive 中其余 counterterms 是否纯时间对称、critical thermal/spin overlap 及 odd conditional source 仍未付，K_*²/(1+B_*)=ξ^{o(1)} 未证。未添加任何物理积分，不改 Gate D。
