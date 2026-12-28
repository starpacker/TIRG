# Raw 奇通道的 actual-initial passive pushforward 价格（无需全局密度比较）
承接 exact raw sign telescope(R)。原 real generator A=[[L0,B],[B,L0]], actual forward p,q chains，q0=0；L0是真被动，B=b1·∇为实际主动。五帧同 detector scalar M_i, |M_i|≤1（box 为实非负，characteristic complex allowed）。不修改实际物理或采样。

在任一已冻结时间链内，奇分量的 inhomogeneous Duhamel 可全历史展开为
    q(t,x)=∫_0^t P0_{t,u}^{M}(B p(u))(x) du,
其中 P0_{t,u}^{M} 是被动真实 L0 semigroup 乘该段已发生 detector multipliers 的 positive-Markov-product（若 M complex 使用 kernel 的 absolute envelope）。实际 p(u) 仍由真实 A, 包含完整 fixed g feedback，不以 passive p 取代。
对任意起始概率 ν（尤其 true active mixture ρ_s），不要求 ν/ρ0 有 uniformly bounded L^p。Jensen 与时间 Minkowski：
    ||q(t)||_(2,ν) ≤ ∫_0^t [ν P0_{t-u}(|B p(u)|²)]^(1/2) du
（放弃 multipliers，|M|≤1）。
保留观测权时更精确：若被动路径乘积权 A_{t,u}=∏ M_j(Y_j^latent)，
    |P0^M_{t,u} F(x)|² ≤ (E_x|A_{t,u}|² |F(X_{t-u})|²)
和
    ||q(t)||²_(2,ν) ≤ t∫_0^t E_ν^{P0}[ |A_{t,u}|² |B p(u,X_{t-u})|²]du .
这只是使用真实被动数学半群，不把实际 forward/reverse path 替成 passive。时间反序的实际链同样由 L0,B 构造，故该 bound 可用于原 raw two-chain telescope。它避免错误地将 L²ρ0 contraction 转移到 ρ_s，也不付全微观密度 ratio 的可能指数费用。它把实际奇可达性的证明精确转成**真实 active-initial passive pushforward 下的有权物理源** B·∇p 二矩。
对 detector box，若能在真实 actual source reachability 上证明
    ∫_0^t E_ρs^{P0}[|A|² |B p|²]du ≤ J_R² ξ^{o(1)} ×（合适的条件观测权 m_C）
则奇分量可直接给 rare-box normalized bound。m_C 是真实观测权，不当然等于 passive 路径权；这一步必须以实际低空间 kernel 比较/conditional density 或独立投影能量证明，不能假定。对 fixed whitened core 的 smooth characteristic tests，可放弃 A 权并使用已有 subpower gradient cost，仍需 actual ∇p 高低模式传播及物理时间归一化。均未证明 R≥4 uniform。
此价格解决了 passive→active density 全场 comparator 的一个具体失误风险；没有支付真实 J_R、p_R 或 K_* 次幂界。不新增任何物理积分，不改 Gate D。
