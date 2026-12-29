# 被动高条件 pair 向固定主动稳态的精确 Stein–current 转移

此前实际被动 high conditional Gibbs 的中心 pair 方差 O(R^-3)、完整随机逆迹 O(R^-3/2) 及低场响应统一界均依赖安全质量。真正固定物理驱动的 active ρ_H|L 并非该 Gibbs，不能直接换用它的 BL/LSI。本页给保留实际主动分布的转移恒等式，特别消去一般低 reversible drift，剩一个高直接 active 源和一个真正低概率流。不是已完成 active covariance bound。

## 1. 条件被动测试函数和主动真实期望

使用原 engineering X 坐标（扩散系数 √2）。固定低 L，L_H^0=Δ_H−D_H U·D_H 是实际物理 Hamiltonian 的被动 high conditional generator，在 safe block Hessian≥cR²。给同一实际路径 observable C(L,H)（例如上一页中心双转移 C_δ，中心 f₀ 使用被动条件均值定义），记 g₀(L)=E_{μ_H|L} C。令
    -L_H^0 u=C−g₀(L),   E_{μ_H|L} u=0.
这是数学被动试探，不是把 active 条件当成被动。可先用有限时间
    u_T=∫₀^T P^0_{H,t}[C−g₀(L)]dt,
    -L_H^0 u_T=C−g₀−P^0_{H,T}(C−g₀)
处理，T→∞ 需各实际配对可积。Q(L) 为任意可积低可测光滑有号测试。真实原 active 稳态 ρ，b=−∇U+g_Rβ，v=b−∇logρ，∇·(ρv)=0。

由实际 ρ 的分部积分（不要求其条件是 Gibbs），
    E_ρ Q(C−g₀)=E_ρ[Q (D_H logρ+D_H U)·D_H u]
               =E_ρ[Q(g_R β_H−v_H)·D_H u].
另一方面真实概率流的全域 solenoidal 恒等式
    E_ρ v·D(Q u)=0
把隐藏 v_H 项移成低流。故精确
    **E_ρ Q(C−g₀)
        =g_R E_ρ[Q β_H·D_H u]+E_ρ[v_L·D_L(Q u)].**       (1)

若使用有限 u_T，右端外加真实 E_ρ Q P^0_{H,T}(C−g₀)。该项必须由实际分布/可积分性控制，不能用被动 L² 尾直接跨 measure。所有乘积可先紧支撑、分部积分后按固定盒真实矩和能量域延拓。沿低坐标的 Du 也须证明存在并满足所需费，不能只拿 high 条件谱隙宣称低导数已证。

## 2. 为什么有用（又为何不能偷换结论）

通常用整态 stationarity 对 Q u 会产生 L_L^0(Q u)，包括未知大 reversible drift、低二阶导数与 active 直接项。(1) 完全消去它们，只需真正不可逆低流的 reached pairing；这与主线方向信息的负范数/条件后验是同一物理对象。

在被动 high 条件中心 pair 的真实方差 O(R^-3) 前提下，
    ||u||₂,μH≤(cR²)^−1 sd_H C=O(R^-7/2),
    ||D_H u||₂,μH≤(cR²)^−1/2 sd_H C=O(R^-5/2),
带真实矩权。以上是**被动**条件范数，不是 ρ_H|L 范数。按原固定物理驱动包络，g_Rβ 全场 engineering L² 粗范最多 O(R^(5/2))（物理径向/四次场控制及 Bernstein），即使达到相同主动 reach norm，普通 Cauchy 只给 O(1) 的直接高源，并不证明临界衰减。故必须支付同一实际 signed coupling 或用更加有方向的低秩测试。这是可执行的瓶颈，而不是新采样要求。

## 3. 真正全场反号选择规则

原零场 b_0 奇、β 偶，ρ_−(X)=ρ_+(−X)。若 C 是总场反号偶（中心真实被动 f₀ pair 是偶），则 g₀、条件 Poisson u 都偶（被动 conditional law/generator 同时反号协变），D u 奇。对偶 Q，Q β_H·D_H u 是奇，故固定正符号支路
    E_{ρ+}[Q β_H·D_H u]=E_{ρs}[d Q β_H·D_H u],
    ρs=(ρ++ρ-)/2, d=(ρ+−ρ-)/(ρ++ρ-).
这显示偶源的直接 active shift 需要真实符号后验因子，不能简单把 g_Rβ 当作方向无关误差。对奇 Q，乘积为偶，不自动有 d。低 current 项也必须按其实际符号反射关系处理，不假定它消失。这里 d 是全态 posterior，不是原 B 五帧 p_B；需要真实 projection/information transport 才能取得 critical Jp。

下一可验收对象是 (1) 两个实际 signed pair、有限时尾以及真实低导数。不会将被动集中或单盒弱响应直接当作 active fixed-drive 临界证明。无新物理积分/确认，Gate D 未通过。
