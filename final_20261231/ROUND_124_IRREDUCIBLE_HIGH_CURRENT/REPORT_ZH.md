# R124 — 不可由高模自身场解释的真实低高电流余量
接续 [R123](https://github.com/starpacker/TIRG/blob/dc16bb27c38591e22785bbc40f33c9b9be7c212a/final_20261231/ROUND_123_LOW_HIGH_CURRENT/REPORT_ZH.md) 与独立协作 [LOW_HIGH_ZH](https://github.com/starpacker/TIRG/blob/59abcfec2acf6a9b9f43f16990f4c23ebc011707/final_20261231/ANALYTIC_ASSIST/joint/LOW_HIGH_ZH.md)。后者已用短边交换与真加权得分将原 R123 下界提升两个盒长幂：
    E||j_H||² ≥ c a² R^(−2) q_L, q_L=E||P_L X||² ,
不再要求低壳四阶相对有界（一般充分大盒）。其复核分支保留独立，不合并。下面真正去除任何只依赖高模状态的电流部分，不能再用独立隐藏 motor 或任意高模自身的瞬时电流解释结果。原 M1、零场、固定驱动、尖球、真稳态、无新积分。

## 1. 真实高侧不可预测余量
L 为最低非零壳，H 为高块，Z=P_L X，Y=X_H。以真实条件均值
    Zbar=E[Z|Y],  q_c=E||Z−Zbar||²,  jbar_H=E[j_H|Y]
定义
    Σ_res=E||j_H−jbar_H||² = E||j_H||²−E||jbar_H||².
这不是按截止背景任意相减，而是唯一的 L² 正交投影剩余。`E j_H|Y` 是瞬时边缘电流 `E[b_H|Y]−D∂_H log ρ_H(Y)`。因高侧真实边缘路径通常非 Markov，**Σ_res 不能冒充全历史 conditional KL 或其不可逆率**。
结论（充分大原盒、一致正系数）：
    Σ_res ≥ c a² R^(−2) q_c²/q_L.                  (1)
并且 q_c>0，q_c≥c/V，因为每个低模方向分部 E[(Z_i−E[Z_i|Y])S_i]=−1，协作同一末态噪声平移给单低方向 E S_i²≤CV。故在原非退化模型中真正的 high-only 电流表示不可能消除全部高侧不可逆性；不是只排除一个人为独立模型。

## 2. 条件中心化反对称矩阵
取原短边 B=[P_H M_Z P_H,K_H]，B 只依赖低壳，不含高坐标导数，||B||op≤C R^(−1)||Z||（每条边波数差 1/R）。χ 不用于本节。记 Bbar(Y)=E[B|Y]，C=B−Bbar，仍是反对称矩阵。定义真实全场 H 方向的散度测试
    T0=−ρ^(−1) div_H(ρ B)=−B S_H,
    T=−ρ^(−1) div_H(ρ C).
从真密度条件分部，
    E[T|Y]=−ρ_H^(−1) div_H[ρ_H E(C|Y)]=0.
T 的全态加权散度为零，故与任意全态梯度正交，包括 −∂H 和 score。以上可在固定盒光滑紧支撑测试定义，再按真密度尾、二矩界取极限。
因此 Cauchy 配对 T 只作用于 j_H−jbar_H。同时按 R123 的精确 Hilbert–Schmidt 计算（C 只是线性替换 Z→Z−Zbar），
    E T·(j_H−jbar_H)=E T·b_H
      = a N_H w_R E[(Z−Zbar)·Z]
      = a N_H w_R q_c .                           (2)
这里 w_R 由最低壳高高格点短边平方差给定；N_H≈V,w_R≈R^(−2)。导数作用于 b 的 curl，C 自身的高坐标变化已被散度分部计入，不能将其删去。

## 3. 真实条件 score 代价，不假设高低独立
设 S_H^m=∂_H logρ_H。直接对条件平均矩阵分部：
    E[T0|Y]=−ρ_H^(−1) div_H(ρ_H Bbar).
因此
    T=T0−E[T0|Y]+Bbar(S_H−S_H^m).                 (3)
第一部分是正交剩余，范数 ≤||T0||_2。协作 LOW_HIGH 的末态鞅证明实际上对任意非负态权 A、均匀固定阶矩且 EA≥c/V 都成立：
    D² E[A||S_H||²] ≤ C EA.
理由为 −D S(X1)=E[M1|X1]，Jensen 后在固定阈值良事件以 ||M1||²≤C、异常事件概率任意负幂 V^(−p)，以 A 的固定阶矩支付异常尾；EA 的下界吸收余项。对 A=Q_L 和 A=E[Q_L|Y] 同样适用，后一者由条件 Jensen 有均匀矩、均值相同。S_H^m=E[S_H|Y]，真条件方差也由同一 E[A||S_H||²] 控制。
因此 ||T0||²_2≤C R^(−2)V² q_L，并且
    E||Bbar(S_H−S_H^m)||²
      ≤ C R^(−2) E[E(Q_L|Y)||S_H−S_H^m||²]
      ≤ C R^(−2)V² q_L,
由 (3) 得 E||T||²≤C R^(−2)V² q_L。
将 (2) 与 Cauchy 合并得到 (1)。整个推导保持真条件电流与 score，不使用 clamped high conditional 代替。

## 4. 物理意义与 D3 的真正缺口
若原 M1 在同一固定驱动下存在共同临界族 R≈ξ，q_L≈ξ^(−(d−2+η)) 且真实低壳的条件剩余 q_c≥c q_L，则
    Σ_res≥c a² ξ^(−(d+η)),
    ξ^(d+z) Σ_res ≥ c a² ξ^(z−η).
这给出的不是任意高侧总平方，而是**高模状态本身不可解释的瞬时高侧电流成分**，更强地指出低高耦合的物理作用；未扣解析背景，也不等于条件边缘路径熵产生。
然而 q_c/q_L 也可能随尺度趋零，实际未知。只有 q_c≥c/V 的通用界不能推出上述增强。真临界族、物理 z、奇异 EPR 幅、J²/Jp、原两相机 KL 指数仍独立未证。因此本轮是 D3 真耦合定理推进，不是 C1 或 Gate D 通过。
