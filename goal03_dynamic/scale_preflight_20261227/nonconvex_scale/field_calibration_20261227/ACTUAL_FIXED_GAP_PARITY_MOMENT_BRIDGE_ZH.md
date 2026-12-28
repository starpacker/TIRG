# 真实固定帧距全电影 signed density 的 parity moment-dual 入口
使用原 .004 五帧真实相互作用连续 active diffusion，固定相机 Gaussian detector（每帧相同协方差），真实 stationary ρ_+。数学恒等式，不新采样，不改原/独立校准协议、不打开确认。此前 exact short-gap coefficient 不得自动外推至此真实电影。

对每个真实电影值 y，令 M_i(x) 为各帧 Gaussian likelihood，原 P_t 为实际 forward semigroup，P_t^† 为其真 ρ_+ time reverse。真实差
 Δ(y)=〈1,M0 P_h M1...P_h M4 1〉_ρ+−〈1,M0 P_h† M1...P_h† M4 1〉_ρ+.
直接 telescope 4 gaps，Duhamel P_h−P_h†=∫_0^h P_(h−s)†(2 T)P_s ds, T=v_+·∇。前后 real prefix/suffix 吸收入 exact functions f_(j,y,s),g_(j,y,s)，用真实 weighted divergence-free IBP：
 2〈f,Tg〉_ρ+ = Eρ+ v_+·(f∇g−g∇f).
因此 exact `Δ(y)=Σ_j∫_0^h J_+(W_(j,y,s))ds`，W=f∇g−g∇f。没有用 identity/OU 替掉传播。

设 W_e=(W+R_* W)/2,W_o=(W−R_* W)/2 为向量场的真实物理 R parity decomposition。由 ρ_+v_+=ρ_s(V_s+V_a)，以及上一阶段 passive true Hodge 关系 aV_s=Π0(c b1), aV_a=Π0(a b1)，得到
 **J_+(W)=Eρs[d b1·Π0 W_e + b1·Π0 W_o].**
原 A camera 对 R identity，但实际 f,g 不是 R invariant；故不能直接删除 W_o。反而 W_o 是真正传播中的 physical parity-breaking feedback 需要付的钱。B 还具有独立 observable parity label，其 odd current 不会被 even sector 抵消。

对任意已冻结 passive scalar trials φ_e,φ_o（分别偶、奇），r_e=−δμ0W_e−A0φ_e, r_o=−δμ0W_o−A0φ_o，利用真实 coupled parity FP：
 J_+(W)= Eρs[b1·(W_o−∇φ_o)−r_e]
       + Eρs[d {b1·(W_e−∇φ_e)−r_o}].
第一个完全是 even signed moment，第二个是 odd target r* 与 d 的配对。上一轮 actual moment dual 对任意 finite menu of stationary/physical calibration constraints T_i,m_i 给
 J_+(W) ∈ Eρs[b1·(W_o−∇φ_o)−r_e] + α·m ± Eρs |r*−α·T|.
因此真实固定 gap 的每个 bilinear 有号贡献可走相同 **无需实际 steady score、无需全场 density ratio** 的 polynomial/character dual 证书。半群试函数近似误差需要另付此前的实际 forward/dual residual（不能误当 r_e/r_o 两个 passive Hodge residual）；为全密度 KL upper 必须对所有 y 统一积分/控制尾，而不仅一个有利见证。

这一步把 actual static 双残差明确嵌入同一原固定 lag 的全 noisy movie，而非把静态系数当成电影。仍欠实际传播 W_o 的临界归一、真实 mixed residual 的统一控制与严格总体 moment bounds；未证明 Gate D。
