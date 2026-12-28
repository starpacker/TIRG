# 原 M1 非零模相机：局域 quadratic gradient 与共轭场不可独立辨识，以及二阶 mass 账本

继承 `tirg_actual_cubic_redundancy/REPORT_ZH.md` 的 exact 真固定 u>0 生成器 translation。这里原 λ=J（不要求弱驱动、r>0 或可逆），非零模 A/B movie law 对额外局域 +εPφ² 的精确等价

    Law(r,H,ε)=Law(r−2ε²/u, H−2rε/u+8ε³/(3u²), 0).

所有物理参数/原实验保持未改；是数学源响应，不是新增采样。

## 1. 真 DQM 相机分数的 rank

设真实相机 density q_{r,H,ε}(y) 在对应参数方向 DQM，scores s_ε,s_H。这是 law 恒等式，而不止某个低矩，故

    s_ε(y)=−(2r/u) s_H(y)    q-a.s.

同一恒等对相机的 time reversal、单帧、全 5 帧和任何 deterministic conditional observation 均一致（条件分数减 marginal 分数）。因此仅使用原相机非零模，局部 Fisher Gram 的 (H, ε) block 为

    I_HH [[1, −2r/u], [−2r/u, 4r²/u²]],

rank≤1。低模 gradient quadratic 与真共轭场不是两个可凭这些电影独立反演的方向，不能将同样的响应重复计入 p/J 竞争。若 r=0，ε 一阶 camera score 甚至严格零；不能由此宣称二阶也零。

但原系统**真正零模物理均值**不是 translation invariant。写 M=E X0，原 X0=Y0+2ε/u：

    ∂_ε M=−(2r/u)∂_H M+2/u.

固定任何 translation-invariant 电影 statistic F 的真实 response，联合 (F,M) 的两参数 Jacobian 按列 H,ε 的行列式

    det [[F_H,F_ε],[M_H,M_ε]] = (2/u) F_H.

若 F_H≠0，真实绝对零模静态观测与 camera response 能区分两个源；若 F_H=0 仍需别的物理观测，不能断言 rank。这个判别解释为何独立静态 field calibration（物理 M）有必要而不能靠时间箭头选场，也说明 local cubic 的实际物理场定价需尊重相机信息退化。若原 protocol 没有 ε perturbation，定理不批准新实验。

## 2. 真实二阶响应不是只乘 first-order field

对于任何真实 camera-law statistic F（含 KL 在存在合法一、二阶导数时），精确参数 map 的二阶链式法则给

    F_εε = (4r²/u²) F_HH − (4/u) F_r,
    F_εH = −(2r/u) F_HH,
    F_εr = −(2/u) F_H − (2r/u) F_Hr.

全部在 ε=0、固定其他原系数。第一个式子的 mass 方向是物理 coordinate shift 所要求的二阶修正，不能用单独共轭场 Fisher 取代。对于 score Fisher 本身一阶 rank 界仍成立。若考虑 independent λ,J 且二者不等，需再加 kinetic a 的参数 map，不能误用此等式。

这些是实际任意 u>0、负质量也成立的完整有限 h source equivalence；没有证明实际 field/mass derivative 的值，未建立已校准 family 的 ξ exponent，也不能把 field response 自动当物理 Jp。它给出精确最小需要付价的两类物理响应（H 与 r），并从数学上防止对一条相机方向重复独立计数。原 R3 已授权512/512 原始数据全部封存不重购，Gate D 未通过。
