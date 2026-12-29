# 真实活性薄外壳：含条件均值的 full physical quadratic 有号 pJ 上界（非各向异性尖锐界）

利用 fn_field_actual_filter_central_moments 的真正 active 同号 full-low-history filter all-p 中心矩。在已经严格证得 pointwise high contraction 的 sufficiently thin outer shell、质量窗 r̃≥−1 等原前提下，n_H=O(R²)（固定 Fourier 径向厚度），Λ≥cR²。这里中心和低历史仍是原物理的分析条件，未将其当作 noisy B 后验的实际条件。

记 m=π H，ξ=H−m 为 engineering high field；agent 的真实中心估计给对所有固定 k
    E(π||ξ||^q)^k ≤ C_{q,k} (n_H/Λ)^(qk/2)=O(1)
（在 pq 偶次等合法整数取值）。实际 full radial stationary tail 另给 E(π Z)^k=O(R^k)，Z=||X||²，故 ||m||²≤π Z，即 all-p normalized mean amplitude 统一。**不假设 m 真为 O(1) 或与 ξ 独立。**

## 1. 完整 thin-shell 二次方差的保守但正幂物理界

对任意 uniform bounded operator M（固定真实乘模/charge matrix），h=H^T M H；对非自伴可分解实部对称形。精确
    h−πh=2 m^T M ξ + (ξ^T M ξ−π ξ^T M ξ).
于是条件方差
    Varπ(h/R) ≤ C R^-2[||m||² π||ξ||² +π||ξ||⁴].
令 u 是原 actual movie mark 在同一 low history 的条件投影，|u|≤1、E u²≤Cp_B²。用 Hölder 和上述 all-p（相关亦可），在 independently finite-power p_B 下
    E[u² ||m||² π||ξ||²]≤C p_B² R^(1+o(1)),
    E[u² π||ξ||⁴]≤C p_B² R^o(1).
因此
    **E[u² Varπ(h/R)] ≤ C p_B² R^(-1+o(1)).**      (1)
仅去掉 mean-direction 时，centered quadratic 仍保留原 agent 更强 R^-2 方差。这里完整 physical quadratic（φ engineering 除 R）得到 R^-1 方差，**并非**已证 anisotropic fixed direction ≤R^-2 的 engineering covariance 或全 mean term 尖锐支付。

同样若另一低 history known 向量 l（例如 fixed-shift 外壳与真正已知低场之间 cross term）满足 ||l||²≤Cπ Z，则原 physical cross；centered h_cross/R=l^T M ξ/R 也有 (1)。两个都属于 true contracting outer shell 的分块 cross 可直接在并块用同一中心范数，只要总维数 O(R²)。如果任一方向 high outside proven shell，不得移用中心矩。

## 2. 真 full movie marks 的有号 covariance 价

令 W 是原 B actual 另一 bounded measured film function（允许未来），E W²≤C J_B²（相应 physical arm 由真实 mixture domination）。同一条件 π 中定义 
    Cπ=Covπ(h/R,W).
不要求 W 已在 cut 可测；真实条件 covariance 可由 full-past martingale projection 计算，原 detector noise 在定义中积分。作为同一 actual joint law，
    |E[U Cπ]|=|E[u Cπ]|
       ≤ (E[u² Varπ(h/R)])^1/2 (E Varπ W)^1/2
       ≤ C p_B J_B R^(-1/2+o(1)).
其中 u=E[U|ℒ]，利用 tower 和真实 conditional Cauchy；无独立性假设。对仅 centered quadratic 部分 Cπ^c 同理得 **p_B J_B R^(-1+o(1))**。任何 deterministic normalized fast kernel 的同样平均成立，two-sided stationary history 使中心 moments uniform in t；p_B,J_B 的实际 finite-power normalization 均需独立证。若未知 p 的有限幂下端，明确保留 Hölder 的 p^{1−1/k} 损失，不擅自声称 subpower。

这已经为 **full physical outer-shell composite covariance** 提供正幂抑制的严格上端；在 engineering h 上需乘回 R，因而不是原 whole-high source 某些目标所需的更强 R^-1/2 engineering 上界。也没有把 p_B 赋给低 history 自身 sign posterior。between-history mean covariance、其他 high bands、actual critical mass margin、安全壳 δ 的实际选择和真正 signed J² 排除仍要继续；Gate D 未通过，无新 physical/confirmation。
