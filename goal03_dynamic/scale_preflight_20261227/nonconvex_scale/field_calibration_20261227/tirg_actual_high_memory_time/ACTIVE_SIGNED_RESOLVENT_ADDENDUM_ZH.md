# 真实主动压缩的有号频率模量：若能证明 high coercivity，不需自伴或 global gap

原真实 active ρ，L=Sρ+v·∇ 为真实 stationary 生成器。P=Eρ[·|低坐标]，Q=I−P。写 A=−QLQ 的闭 coercive form compression（若仅在核心已定义，必须验证闭性及逆的存在后使用本定理，不能直接把 QLQ 视为 Markov generator）。真实一阶能量 E(w)=Eρ|∇w|²，skew 真电流不贡献实部。唯一强制的**高条件**尺度假设为

    E(w)≥η ||w||² for w∈Q form domain,

（原真正主动 R3 全局 Poincare 可给 η≥1，但尚缺 critical η~R²；被动上一报告已证明 η=K_*+r，不可未经证明移植到主动）。假设 A 与 adjoint 的 resolvent 满足标准 coercive form existence，令 R(z)=(A+z)^−1, Re z≥0。对 F/G 为真实 Q form dual，能量测试给

    ||R(z)G||_E≤||G||_E′,
    ||R(z)G||_2≤η^-1/2 ||G||_E′,

adjoint 同；不需要小 skew，不出现全局 gap 的 inverse。由 resolvent identity，严格的**有号**频率差

    |⟨F,[R(z)−R(0)]G⟩|
      = |z| |⟨R(z)*F,R(0)G⟩|
      ≤ |z| η^-1 ||F||_E′ ||G||_E′.

还可由 R(0) 在 L² 的 norm≤η^-1 与两端 dual-to-L² 控制得到
    |∂_z^n ⟨F,R(z)G⟩| ≤ n! η^-n ||F||_E′ ||G||_E′, n≥1, Re z≥0.

这控制真实 active Q 的 zero-frequency signed transfer 与有限低频差，避开高频绝对时导数、square-function 或 normality 假定。令 z=iω，若真正 active η~R²，且 source dual relative norm 已付，则同一 signed channel 的 frequency modulation 为 O(|ω|R^-2)。原固定帧距 h=.004 下 ω~1/h 为固定工程尺度，但完整 movie kernel 仍有 endpoint/high frequency tails，不能以一个 resolvent 点代替全部。

用途：把真实 active high memory 的难点明确拆为 (i) 实际条件 coercivity / compression existence；(ii) zero-frequency signed mixed overlap；(iii) source dual normalization 与其他低频/电影尾项。没有自行假设 (i)–(iii) 成立，没有把 Gaussian 或 passive gap 当 active。无新物理积分，Gate D 未通过。
