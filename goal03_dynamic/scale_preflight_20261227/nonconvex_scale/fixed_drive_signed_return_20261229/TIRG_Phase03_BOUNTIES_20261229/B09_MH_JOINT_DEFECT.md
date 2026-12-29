# D-B09 · 一个真实 MH posterior step 的联合 accept/reject defect（P1，短独立协作）

**定位：** actual posterior 收紧由另一线程负责。本 side task 仅提供一个命名 step 的独立数学误差拆分，不另开昂贵控制 sweep。已有冻结回放中 48.45× development 改善只缩小 certified log interval 约0.40%；真正目标是 joint true-kernel defect Qσ H_m−H_{m+1}，保留 accept/reject cross term。

从负责 posterior 的 agent 获取一条明确的 Qσ,H_m,H_{m+1} 定义与其已授权 immutable replay receipt（如果缺，报告 BLOCKED，不重跑数据）。在同一真实提议/权重下写精确
    Qσ H_m(x)−H_{m+1}(x)
      =H_m(x)−H_{m+1}(x)+E_q[a(x,Y)(H_m(Y)−H_m(x))].
将 self-loop 与 accepted increment 联合处理。对 a(Δ)=exp(−[Δ]_+)，参考现有 trial cost Δ₀，a₀' = −e^(−Δ₀)1_{Δ₀>0}，全局
    |a(Δ)−a(Δ₀)−a₀'(Δ−Δ₀)| ≤ (Δ−Δ₀)²/2
        + |Δ−Δ₀| 1_{[min(Δ,Δ₀),max(Δ,Δ₀)] touches 0}.
Away from switch 使用二阶导≤1；跨 switch 保留一阶导 jump 的实际 fee。不要分别给接受与拒绝绝对上界丢掉同一 increment 的有号抵消。

## 验收

给一个指定原 step 的 signed interval 或 rigorous weighted L² bound，分开 smooth remainder、switch region 和已有中心，并量化对原 certificate 的影响。如果实际 weighted switch probability、increment conditional mean 缺失，列出确切待证 moment 而非新采样。不得把 development replay 降低直接解释为 certified log interval 改善，更不得把 MH 启动/离散积分结果外推连续稳态 KL 而无既有 transfer。
