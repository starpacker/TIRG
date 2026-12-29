# 从 actual signed source 到 H_A²级：使用原 A direction self-test，而非把 TV 直接平方

原 camera A fixed physical sign（或先在对应 true playback mixture m_A 上处理）。令 w_A=E[ε|Y_A]，H_A=E_{m_A}w_A²。对于实际 signed direction linear functional ℒ(O)=E[ε O(Y_A)]，ℒ(w_A)=H_A。于是：

- 仅证所有 |O|≤1 有 |ℒ(O)|≤K p_B J_B，最多立即给 H_A≤K p_B J_B。
- 若对于原真实 self-test O=w_A 能证 |ℒ(O)|≤K p_B J_B sqrt(H_A)，即得到 **H_A≤K² p_B² J_B²**。不需对所有 L² 测试 uniform，也不要求 actual joint density 的 pointwise lower。
- 若 signed source decomposition 中还存在 b（独立 reference/mismatch tail），且 H_A≤a sqrt(H_A)+b，则严格 sqrt(H_A)≤(a+sqrt(a²+4b))/2≤a+sqrt(b)，H_A≤2a²+2b。若 b≤p_B²J_B² ξ^{o(1)}，保留所需平方阶。不能使用只有 b~p_BJ_B 的误差。

## 哪些已证工具可保持 sqrt(H_A)

给真实同一个 joint physical/movie law 上的源 E[q_B C Θ O]，q_B 是 actual B measured sign posterior 有 E q_B²=p_B²，O=w_A 在相应真实 play/arm baseline 的二矩经 verified mixture conversion ≤const H_A。**不假定二者或源独立。** 若 C 为此前已验证的 rare-weighted normalized pair/return scalar，满足 E q_B² C²≤C p_B² ξ^{o(1)}，且 Θ 是另一个 actual physical reached direction，其真实 normalized high moments ||Θ||_k≤J_B ξ^{o(1)} 对任意固定 k，O bounded，则
    |E[q_B C Θ O]|
       ≤ sqrt(E q_B² C²) sqrt(E O² Θ²)
       ≤ p_B J_B H_A^(1/2−1/k) ξ^{o(1)}.
若 H_A finite-power lower，任意 fixed k→大使亏损 subpower，得 desired self-test budget。若尚未有 H_A lower，也可直接解不等式：
    H_A≤K p_B J_B H_A^(1/2−1/k) ⇒
    H_A≤(K p_B J_B)^(2k/(k+2))
对任意 fixed k 成立。在 p_B J_B 有独立 finite-power lower 时，这也是 H_A≤p_B² J_B² ξ^{o(1)}，不需要先证明 H_A 有 lower。当然 b residual 若非同阶必须单独定价；例如 H_A≤a H_A^β+b (0<β<1)，若 H_A≥2b 则 H_A^(1−β)≤2a，否则 H_A≤2b。

**重要缺口**：如果 Θ 只是另一个 L² 小的 bounded posterior W_B，普通 L^k norm 不一定是 J_B（rare saturation 可使之 loss），不能套上述第二步。若源是 product martingale 的 H¹ pJ 价，则再引入 w_A 需要共同 true reached weighting 或目标型 controlled negative norm，不能假设 E|U W w_A|≤p_B J_B sqrt(H_A)。对不同 movie/cut baseline 的 projection 也必须验证。

这一 self-test 规则把之前真实 rare-weighted physical amplitudes、finite visible relative-L² derivative 和原 H upper 的具体成功条件分开，辅助 D-B03/D-B04 逐行 audit。没有 claim existing C_o+D_o 全部完成此 self-test，也没有从 TV 直接推 squared exponent。原 fixed-arm 与 mixed-label 需用已证 posterior identities 正确转换。Gate D 未通过，未增加 physical samples。
