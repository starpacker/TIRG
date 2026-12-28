# θ 方向成对物理 score 的有号 flux：parity defect、共同路径 posterior 与条件归一
2026-12-28。原 H=0 parity pair R (spin sign×π translation) 固定可见 A, true ρ±, v± 分别是实际 stationary density/current。无新物理实验。

## 真实路径 mixture
固定 θ∈[0,1]。P=Qθ^+ (drift b_P=∇logρ_++θ v_+ 启动ρ+)，Q=R_*Q_{−θ}^+=Q_{−θ}^- (b_Q=∇logρ_-−θ v_- 启动ρ−)。A latent third Z 和 noisy shared B 经 R 不变，成对 signed candidate j_θ^+ + j_{−θ}^+ 是 P 与 Q conditional θ-score flux 的差。path scores S_P=½∫v_+·(dX−b_P dt), S_Q=−½∫v_-·(dX−b_Q dt)，− 是 θ parameter derivative of Q_{−θ}^-；ρ±不依赖 θ。共同 path coordinate 的 Itô integrals, finite-R energy/AC domain 如前。
M=(P+Q)/2，a_t=E_M[σ|path≤t]，a0=d(X0)。共同 innovation drift bar b=(1+a)b_P/2+(1−a)b_Q/2，dX=bar b dt+√2dW̄。写 S=(S_P+S_Q)/2,D=(S_P−S_Q)/2。
利用 actual parity currents ρ± v±=ρ_s(V_s±V_a), d=(ρ+−ρ−)/(ρ++ρ−), C=V_s−d V_a，真实
 v_++v_-=2C/(1−d²), Δb=b_P−b_Q=2(∇d+θ C)/(1−d²),
 D_t=(1/(2√2))∫_0^t(v_++v_-)·dW̄ +(1/8)∫_0^t[(1+a_u)v_-−(1−a_u)v_+]·Δb du.
当 d=0 则 C=Δb=0,D=0,P=Q,a=0。一般奇异因子不能直接按 unweighted norm 替换。路径 posterior derivative ∂θ a_t=(1−a_t²)D_t exact. 真实 bounded path-posterior weight 接口，非已付 norm。

## 条件 paired flux exact polynomial weight
给定 B=s, r=E_M[a_T|B=s]，M_s 与 P_s,Q_s 的 density weights w_P=(1+a_T)/(1+r), w_Q=(1−a_T)/(1−r). r∈(−1,1) actual noisy B positive under both. 在 M_s×M_s iid copies (primed), Z,Z′ actual third latent, K_z=(Z−Z′)∫_0^1 φ_α(z−Z′−t(Z−Z′))dt. Conditional score differences eliminate means exactly:
 jθ+j−θ = ½ E_{M_s²}[K_z{(w_P w_P′−w_Q w_Q′)(S−S′)+(w_P w_P′+w_Q w_Q′)(D−D′)}].
第一项是路径分布差乘共同 current score，第二项真实 physical score mismatch。无 full ρ 比较。乘 (1−r²)^2 后 coefficients bounded:
 W_−=(1−r)^2(1+a)(1+a′)−(1+r)^2(1−a)(1−a′),
 W_+=(1−r)^2(1+a)(1+a′)+(1+r)^2(1−a)(1−a′).
d=0 时 P=Q,S_P=S_Q，candidate jθ+j−θ=0 pointwise，不需再 flux projection。一般纯共享 score 在 iid differences 中消，conditional rare shared r→±1 的 KL 价格仍不能丢；unnormalized weight 可用于 posterior increment/relative H，但原 KL 上界 E_{P_B} 需相对 tail。
由于 K_z 只依赖 Z,Z′，可先将 actual scores 分别投影到各自 conditional (B,Z)，再在 10D latent history mixture 作相同代数；不需以 full hidden path mismatch 代替真实 visible mismatch。

## 真实物理障碍
欲 E_min≤p²J² ξ^{o(1)}，global JS small 或 v energy small 均不够。需真实 conditional path/visible mismatch × current score, D mismatch 需 C,∇d projected transport/control, 不能认为 a²/d² 点态 small；endpoint/conditional densities 与 partial Gaussian vector flux K_z energy 仍 true weighted。Independent physical p_R 非全场 d 或 JS 的定义。协作者 conditional square-root/Hellinger inequality、raw d×B branch covariance/tangent gradient 互补。严格分离一项分布差×current 与一项 defect-score 差，两项 uniform pJ 仍未证明。Gate D NOT PASS，无新积分。
