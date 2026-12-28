# 原零场 R3 D3 有限间隔总配对：低阶有号尾源共同约束定价（负结果）

**低阶源已有共同 signed band 的严格区间，但仍不足以证明原 D3 总配对 (T_D) 的正号。** 原 r=u=1,H=0,g=.02,R3 原冻结 h=.004，中帧 D3 硬门；使用 fn_history 的两列数学导出 D3_TAIL_LOW_SOURCE_ROWS.json.gz（SHA bd6ced4ac10e3cacbe50bbece785ecc61d0f89921a61801eccc9bad09b4823b3）。未修改原相机、无新物理、无确认、无校准分支混用。该导出只保留 detector-damped 总径向 n≤1 的 Laguerre low modes，包含 K/h 加权静态 leading J 和 H/(2h) 加权 signed S0 初始 transport component；**不是完整真实 finite-h tail**。源作者已核实归一化：两列合计是单复实配对 ℓ_h=Re E[g_out m_h,c] 的 low leading + S0，原 full real (T=2\Re\) 要乘2。

## 同一原 7959 带约束精确回放

源原7,927 nonconstant rows、两列，共同 Gram 和 D′ inverse direct 以原 weight m/(o∏q) exact rational 补齐，未重构或优化物理源。Prepared source SHA7913a8f1b93136259c2a6586d9b50f08fd662820a87b6df944218e17c29dbc6a。31,855,744 原矩阵 records及 norm2=14703608129943967024173040910 完整核对，匹配6444源轨道/67287 records，全部负频率源入带，正高阶未匹配合法。原 exact lower matrix SHA bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec 不变，旧 error²0.11938837794141469 精确复现。独立 rational replay 验证 Gram/direct entries，49逆 Gram，7 residual norms，4 individual support directions；另对共同方向 (1,1) 两侧 exact replay，未把同一 density ball 作为独立预算重复支付。

## 结果

|signed source|单复实配对区间（µ）|
|---|---:|
|tail static lead|[−5.0923130,+5.2608534]|
|tail S0|[−1.6224475,+1.6575901]|
|lead+S0 共同预算，含 coefficient round fee|**[−6.7087326,+6.9122244]**|

原导出 coefficient rounding fee=8.84783277794e−29 已付；共同低源区间精确有理数与每个 β 参数保留。转 full real T 的 low tail 为 **[−13.4174652,+13.8244488] µ**，仍大于原未门控严格 T 下端9.1726983420694 µ。两列源的 g4 center 3.20537024736e−8 和5.69979416032e−10（不从中心推断实际总体），source-aware protected common interval 仍跨零。故即使把所有剩余真实 transport 和高径向模式费假设为0，这个现有 low-mode certificate 自身也不足以保证 (T_D>0)。协作者独立高 Laguerre remainder 的粗绝对 finite lag 单配对费用0.0069895402，另有低模 S(s)−S0 transport 未付；都不能冒充0。

已独立证明的原 D3 projected C_D>2.65057694911e−7 不受此失败影响。该投影是固定 β 的 latent 物理通道有号分量，不是总 T_D、S_D=2C_D−T_D 的符号或区域 KL。未来应直接对 full signed joint T_D/S_D 源与 actual temporal propagation 做共同约束，避免绝对 tail 或仅 static source替代 h=.004。Gate D NOT PASS。原 9×9 dominance 和其他 band forms 均保留，本次 7×7 新源另目录。
