# R99：实际低频恢复系数与近 OU 曲率的不可逆流下界
2026-12-31。仅解析 + R92 已有矩账本算术复核；0 新积分、0 新 movie、0 确认集。原零场与独立 field/mass 校准明确分离。Gate D NOT PASSED。

## 1. 一个实际非平衡 coordinate-current 的精确矩下界
对真实有限 R 连续稳态的任意规范 real Fourier coordinate x_i（q 亦可），b_i=Lx_i，D=1/V，s_i²=Var x_i，χ_i=V s_i²，C_i=−E∂_i b_i=9κ_i²+τ+E∫X²/6（对实 Fourier 非零方向用平移不变，active trace 期望零），B_i=V E b_i²，j_i=b_i−D∂_i logρ。
一维 x_i marginal 在真实稳态零通量（实线上可积），故 E[j_i|x_i]=0，E[b_i|x_i]=D∂_{x_i}logρ_i。真实全态 score 分部积分：
```
E[j_i b_i]= E b_i²−D C_i = D(B_i−C_i).
```
以 r=b_i−E[b_i|x_i] 作 current witness：
```
E[j_i r]=D(B_i−C_i),
E r²=E b_i²−D² I_m ≤ D(B_i−1/χ_i),
```
I_m≥1/s_i² 为一维 Cramer–Rao。由 Cauchy：
```
V E j_i² ≥ (B_i−C_i)²/(B_i−1/χ_i),     B_i>1/χ_i.    (★)
```
当分母0，真实等号条件迫使 residual r=0 与 B_i=C_i，令该证书下界0，不是发散。若有限档案点值 B_i<1/χ_i，说明稳态约束未获认证，不能代入。较粗且无小分母证书为 (B_i−C_i)²/B_i。原 R42 对 conditional force variance 的界不是 current 本身；(★) 则是直接 actual irreversible probability current 贡献的下界，不假设全模型可逆或高斯。

若有其他 static witnesses g，亦可使用向量形式：E[j_i g]=E[b_i g+D∂_i g]，先去纯 x_i gauge（不改响应），用其协方差矩阵 G，得 E j_i² ≥ cᵀ G^{-1}c（奇异时在可辨子空间用广义逆）。与 R92 的方向 Fisher 上界是独立的双向证书。

## 2. 物理后果：真正软模若还保持近 OU 曲率，则必须耗散
对中心化 f_i=x_i−E x_i，真实 time-even correlation C_i^time(t)=E[f_i(t) f_i(0)]。稳态 Itô product identity：
```
(C_i^time)'(0+) = −D,
(C_i^time)''(0+) = 2 D C_i−E b_i².
```
定义初始斜率时钟 χ_i、短时归一化曲率 K_i=(C_i^time)''(0+)s_i²/D²，与 R88 一致；K_i=χ_i(2C_i−B_i)。因此可将 (★) 写成
```
V E j_i² ≥ (C_i−K_i/χ_i)²/[2 C_i−(K_i+1)/χ_i].
```
如果某实际临界软模族（不是由本轮假设出来的事实）满足 χ_i→∞、C_i 有严格统一正下界和有限上界、K_i=o(χ_i)，则
```
liminf V E j_i² ≥ .5 liminf C_i >0.
```
特别有界的 K_i（近 OU 短时曲率是一种）足够。对原零场原质量窗口，旧严格 C0=Λ≥.098（ROUND12/27/42 的原实际 restoring 下界），故若真正临界族的 K_q=o(χ_q)，则 liminf V E j_q²≥.049。**这是一条 actual soft-mode EPR 分量的条件性非零下界**；此前 R92 只给统一 RMS 消失上界，它与本下界并不矛盾（D→0）。若这样的条件对增长的软实 Fourier 子块一致，则可对 V E∑j_i² 求和，但没有证据宣称这一致性，也不能将它等同于已扣除 UV 的 singular EPR。

反过来可逆 steady law 必有 j_i=0，故 B_i=C_i、K_i=χ_i C_i。软模 χ_i→∞ 且 C_i>0 时，归一化短时曲率必发散；故“近 OU 两点时钟”并不说明低模没有隐藏不可逆流，反而在真正恢复率与临界软化同时存在时要求实际低坐标 transport current。孤立 coordinate marginal 仍可完全看不到该 current（E[j_i|x_i]=0），所以此下界**不能直接推出原相机 A/B 时间逆转 KL 的大小或 θ**。真实物理长时间 z 与短时 K 的极限不能交换；K=o(χ) 不由普通 finite-size scaling 自动推出。

## 3. 已有独立场校准 R92 矩的算术复核
读取不可变 commit 92fc70d8134662f0b48c3bf0867c4b5a6cd92ef7 的 R92 全量矩 JSON，按 (★) 以 64-bit arithmetic 重算原始/控制、粗细步、根/删链结果。未增加任何数据，也不把独立场与原零场 Λ 数值混用。
| R（细步 CV） | B_q | C0 | lower 表达式 | upper 表达式（R92） |
|---|---:|---:|---:|---:|
|3|.355179|.342408|.007833|.042657|
|4|.185691|.181696|.002287|.055500|
|5|.123197|.117727|.002098|.076883|
|8|.060157|.052930|.002897|.107903|

R8 两个独立根 lower 表达式 .003187、.002647，删一链范围 [.002135,.004842]；coarse 与 raw 继续保留（raw fine .008212，更大）。R4 一根 B−1/χ≤0，按规则标 null；这提示不能将有限 burn/有限步的点式认证推到真实总体。R8 真正驻定后才可以将正值作为概率流的实际严格 lower；现有归档尚无总体误差包围，故连 R8 的数值区间也只称 **矩证书表达式点值**。这比 R92 的粗 lower point 为0 更有信息，但**不升级 Gate D**。

## 4. 研究价值和限制
R83 的筛蔽必要条件、R92 的实际流上界、R99 的 true current curvature lower 形成一个可验证的闭环；如果真正 interacting 临界族存在，且恢复系数/时钟条件成立，就不能将完全隐藏的软模 current 描述成可逆 OU，即使静态 χ 与初始两点 clock 很相似。R97 已证明固定 R 的 Hermite resource law 到临界 θ 的联合极限需额外观测 contrast 竞争条件。当前 still 缺真实临界族、全带条件反馈、同物理框架时钟及 A/B 跨尺度定量，不宣称通过任何未闭合门槛。
