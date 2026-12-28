# 原固定帧距有号典型见证：真实双残差误差保留非可逆因子
对于用户要求的 fixed .004 actual five-frame lower，可在原电影使用 bounded gated pair contrasts F_01 与 F_34 的 reversal-odd 平均。独立 detector gate/test convolution 给真实状态函数 f,g，任意 pair spacing h=.004 的真实 signed contrast D(h)=〈f,P_h g〉_ρ−〈g,P_h f〉_ρ（整体 normalizing constant另计）。真实 L=−A+T，T=v·∇ actual skew, 不将 static current 代替 propagation。该页给真实双残差误差的更细签名，未获取新数据。

## 1. 从 forward trial 与其 adjoint residual 的精确 Duhamel
任意冻结 forward test functions u_f(s),u_g(s) with u_f(0)=f,u_g(0)=g。R_f=∂_s u_f−L u_f, adjoint residual R_f†=∂_s u_f−L† u_f=R_f+2T u_f，g 同理。两次 Duhamel 给
 〈f,P_h g〉=〈f,u_g(h)〉−∫〈u_f(h−r),R_g(r)〉dr
 +∫_(s+r≤h) 〈R_f†(s),P_(h−s−r) R_g(r)〉dsdr.
反向互换 f,g，并对 trial part integration by parts：
 D_trial(h)=∫_0^h [〈u_f(h−r),L u_g(r)〉−〈L u_f(h−r),u_g(r)〉]dr.
实际 prior shell/Krylov skew trial 即此，不需未知 reverse score。
**Exact error** E=D−D_trial，代入 adjoint residual 并在 common R term 交换 s,r：
 E=∫triangle 〈R_f(s),(P_τ−P_τ†)R_g(r)〉
   +2∫triangle 〈T u_f(s),P_τ R_g(r)〉
   −2∫triangle 〈T u_g(s),P_τ R_f(r)〉,
 τ=h−s−r.
这消掉了 common passive symmetric residual product：三个剩余项都含真实 nonreversible T（第一个通过 P−P†）。若 T=0，则无论 trial approximation 如何粗，D_trial=0, actual E=0 exact。不能再将两大对称误差独立绝对值支付而假装它们构成 true antisymmetric signal。

## 2. 实际 sector / directional energy 可严格付混合两个项
真实 forward dissipation ∫_0^a ||A^1/2 P_τ z||² dτ ≤||z||²/2。无需假定点wise analytic smoothing。固定 r, Cauchy in s 与 H^-1/A-energy duality：
 |2∫triangle〈T u_f(s),P_τ R_g(r)〉|≤√(2h) ||T u_f||_(L²_s H^-1) ||R_g||_(L²_r L²).
另一项同样。H^-1 T u_f 可用真实 weighted divergence δρ[(u_f−c)v] 或先前 directional current bounds；unknown reverse score 不是此误差必要输入。对 bounded gated low tests，优先使用实际低投影，否则全场 moment cap 仍会过大。

Common residual propagation 的项用 true Duhamel
 P_τ−P_τ†=2∫_0^τ P_(τ−u)† T P_u du.
故对每一 s,r
 |〈R_f,(P_τ−P_τ†)R_g〉| ≤ √2||R_f|| [∫_0^τ||T P_u R_g||_(H^-1)²du]^(1/2),
亦可与 trivial 2||R_f||||R_g|| 取 min。第一项仍需**真实 hidden residual propagated current**，不能直接用低阶 f,g 的 small T 代替。这明确定位了原 .004 stiff passive remainder 里哪一部分可因 parity/skew 精确消失、哪一部分必须付。

## 3. Signed local lower 路线
若同一 frozen typical gate/test 的 D_trial 有正确符号下端，减去以上三项经 independent rigorous upper 的真实 fee 得 |D(.004)|>0，即可用 ACTUAL_TYPICAL_PATH_TAIL_LEDGER_ZH 的局部 I lower，并另外扣 true latent extreme path leakage。不得用 nominal finite chain SE、单次 weak response 或未经付款的 Taylor 代替严格 fee。this error identity 在原 h 下确切成立，但尚未得到足够小的实际数据/算符 bounds；A/B full movie KL upper 也需独立，不宣称 Gate D。
