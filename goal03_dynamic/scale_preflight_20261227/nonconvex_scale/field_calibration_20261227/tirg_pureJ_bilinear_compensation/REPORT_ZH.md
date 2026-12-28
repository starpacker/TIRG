# True passive even movie：纯 J² 的物理 field/gradient 账本与真正剩余 source

数学-only，实际 interacting Gibbs 被动基点 u>0、finite Galerkin、diffusion D。结合 exact coordinate/mobility Ward、actual cubic redundancy、even movie bilinear kernel ℬ_Y(j,s)。目标是把 pure J² competitor 的 stationary score 拆为独立物理源和真正未付项，不能用裸 J label 宣告零。真实固定 drive critical limit 仍未证。

## 1. 原 J score 的确切数学分解

令 n_dim 为完整 retained real modes（不是 shell density n），G=∇U=KX+rX+uPφ³/6，M=P(φ·) symmetric. Pure J drift VJ=−2 M KX。引入自伴 mobility tangent

    Qmob f=2D M:∇² f+2(D div M−M G)·∇f.

Qmob = (2D/μ) div(μ M∇f) 在 passive μ stationary mean-zero（数学 tangent M 不必让有限幅度 mobility 全局正）。纯 J directional operator 写成

    VJ·∇ = Qmob −2D M:∇²
         + [2r Pφ²+(u/3)P(φ Pφ³)−2D div M]·∇.

在完整 Fourier basis，div M=n_dim e0 exact. 将后一 bracket 再拆

    2r Pφ²+(u/3)Pφ⁴−2D n_dim e0
           −(u/3)P[φ(I−P)φ³].

对 passive 一阶 stationary score 的 Poisson equation, source linear，Qmob score=0。定义 s_C=Pφ² gradient source 的 centered score = (∫φ³/3)/D−center；s_Q=Pφ⁴ gradient source score=(∫φ⁵/5)/D−center；s_H=e0 physical field centered score=X0/D−center。于是严格

    s_J = 2r s_C +(u/3)s_Q −2D n_dim s_H + s_noise+s_proj,

其中 s_noise 为数学 missing correlated noise tangent −2D M:∇² 的 stationary score，s_proj 为 sharp projector drift source −(u/3)P[φ(I−P)φ³] 的 score（两者仅解线性 Poisson / form equation，不要求独立物理化 diffusion）。这不是假设这些 source 分别真实施加，也不混合实验协议。

## 2. 代入 true even movie bilinear kernel

真实 even observation leading J² 响应是 ℬ_Y(j_J,s_J)，j_J=VJ−D∇s_J true solenoidal first current。之前 finite-u exact uniform field translation Ward 对 raw local +εPφ² gives camera F_ε=−2r/u F_H−4(λ−J)/u F_a. 在被动 λ=J=0 再对 J 微分，pure a drift 是 reversible ⇒ F_a=0 at baseline。对整个 even movie signed second coefficient（用已合法 weak/DQM 导数）：

    ℬ_Y(j_J,s_C)=−(2r/u) ℬ_Y(j_J,s_H).

故 exact source-level ledger

    ℬ_Y(j_J,s_J)
      = −[2D n_dim+4r²/u] ℬ_Y(j_J,s_H)
        +(u/3)ℬ_Y(j_J,s_Q)+ℬ_Y(j_J,s_noise+s_proj).

也就是说纯 J² 的 local cubic potential 成分在此实际 observable 中与 physical field response 是同一方向；raw n_dim tadpole field term 也显式暴露。尚不可把剩余 quintic, missing-noise, sharp cutoff score 当作 field 或自动 irrelevant。此前真 physical thin-shell local gradient及 residual higher shell order 支持 high-generated local part，可是这里 whole low effective law 和 actual full movie 的 residual仍存在。

## 3. 真独立静态 field/mass calibration 的影响及限制

若 actual independent r,H calibration 对 pure J at passive parity-even target 维持 M=0 与 centered C，通常 parity gives r′(0)=0，H′ determined by **true static M response**（H susceptibility nonsingular 时）。此时 score s_J^cal=s_J+H′ s_H（若 baseline 已破 parity，还须保留 r′）。Gradient H 方向不改 first current j_J；上述 field coefficient只被 H′ 加修正。不能把 H′ 擅自取成 2Dn_dim+4r²/u 来消箭头。Gaussian matched pure J² exact negative例子证明静态 M,C 校准不保证全部 terms cancel.

此式给出 true interacting even camera 必须独立价格的三类：真实 field response；quintic potential source；nonlocal/missing-noise/projection response。要证明最终 J² 不强于物理 Jp，必须对实际 conditional bilinear residual 和 actual eigenfield scale 给相对界，而非把梯度 potential gradient source 仅按是否 invariant 筛掉。u=0 不能除 u；Gaussian 结果通过独立正确 static-match proof处理。非微扰固定 drive 仍需真实 path parity telescope，不许交换 u,R limits。零新增物理、确认不动、Gate D NOT PASS。
