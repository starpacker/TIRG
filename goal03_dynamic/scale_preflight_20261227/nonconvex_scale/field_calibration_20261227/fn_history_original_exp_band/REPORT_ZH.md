# 原 R3 λ=1 指数门：复用原 7959 已验证约束阵的两列有号 static 定价

原零场 R3 r=u=1,H=0,g=.02，original detector h=.004 未变。但本次新增两源是**静态** polynomial current，λ1 K1/K2。没有运行新物理，不引入共轭场校准数据、无确认，原 9×9 dominance forms 不动。独立目录的两个符号链接只读复用原 source/band；此处新 7×7 forms 单独保存。

## 精确带约束重放

源 SHA428eef614b2fefb6c4e8d78e536b1b95a226534dd9e076b65e88642f30cd6eb2，21732 nonconstant orbit rows 包含最高10阶（ranks 2:3,3:4,4:81,5:75,6:1609,7:278,8:5995,9:605,10:13082）。原 g4 ≤4阶，restricted actual L U_H 的低阶贡献高 rank>8 确实零；直接 W×W 的 D′-inverse 仍保留全部高 rank。独立 three fixtures 包含高 rank，用完整 original generator 列对照 restricted exact result。所有31,855,744原 band records、norm²14703608129943967024173040910、source layout 一致；8035源 rows 匹配、73274 records；全部负频率源 rows 必须命中，正高频未匹配合法。原 exact lower matrix SHA bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec，floor=72000916284960099/295147905179352825856，原旧五列 residual and baseline error²0.11938837794141469 复现。新增两列 exact residual raw norm 1.7980817403263944e−11 /1.7980804815569757e−11，整组 inverse action 以原整数格验证。

以原 source-aware energy（见原 verified dominance report）：4k[d x²/v+λx]≤Q；对每个 source 取 ±e_i，浮点只提议旧四辅助参数和 λ；所有 Q、平方根、支持上端 exact rational 重新计算，并与原独立 L² ball 取小。独立 no-optimizer replay 对 direct Gram/D′ 矩阵全部8 entries、49 inverse Gram entries、7 residual norms、4 support directions 均 PASS。

| 选定 source | g4 signed center | 旧 L² ball radius | 新带约束静态 polynomial 区间 |
|---|---:|---:|---:|
|λ=1, K1|2.19364230355e−7|1.43657541170e−5|[−8.10913005399e−6,+8.40490969338e−6]|
|λ=1, K2|2.13709357017e−7|1.67704691893e−5|[−9.23001144059e−6,+9.64356748460e−6]|

新带约束半径缩约40%，然而 signed interval 仍跨零，且实际 λ gate approximation residual 未包含在 polynomial interval 中，前一 packet 的精确 λ1 residual fees K1/K2 1.98107e−5/3.71314e−5。不能由低阶源 sign 反推 actual static，更不能代替真实 h=.004。λ1 对 D3 exterior fee4.20883e−8 是独立已算的实际 tail 上包，但 actual full tapered signed current 未证。

## 原单 Q 主导到 D3 的正确后续目标

保持原全域 latent β=ell_h/G，不能在门内重新拟合 Q；这是物理单通道的固定系数，而非以 A/B 比值定义 p。令 W_D*=E[χ(Y0)W_obs*|X0]（χ 为原噪声中帧 D3 gate），T_D=2Re E[W_D*m_h]，C_D=2β Re E[W_D*Q]，S_D=2C_D−T_D。T_D>0 且 S_D>0 立即给 C_D>|T_D−C_D|。原全域已有 T>9.172698342e−6、S>1.209709~e−6，但局域化只需联合 transfer 两个源，尤其 S 的正确差为 2Re E[(W*−W_D*)(2βQ−m_h)]，不应逐项 absolute C、T 付两次，也不应将 β 的不确定性当作自由重新拟合参数。指数 taper 另一个 gate；上面的静态 λ polynomial 负结果不能用于 T_D 或 S_D。实际有号门源和 true P_h propagation 仍未付款。Gate D NOT PASS。

所有文件新独立目录，原 verified baseline/9×9 dominance 证据 unchanged。完整 matrix/p buckets 按原 BAND.sha256 已验证，未重复聚合到新 archive；source 本体和原 provenance 是复算 dependency。新 7×7 SOURCE_AWARE_FORMS.json、SOURCE_RHS、DIRECT_CROSS、rational β/support 与 exact replay 均封存。
