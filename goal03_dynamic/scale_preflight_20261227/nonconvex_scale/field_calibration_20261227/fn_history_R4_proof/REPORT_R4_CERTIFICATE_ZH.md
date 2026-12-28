# R4：有限三维连续被动参考的弱 B 系数严格符号证书
独立校准连续分支，未修改 R3/R5、离散 MH 原路径和任何物理时间箭头/确认数据。N=257；实际二进制 r=-2824368326310815/36028797018963968,u=6004799503160661/4503599627370496,g=624037069724317/36028797018963968,m=6547816333015511/2251799813685248。全部公式、Hodge 恒等式、规范和变分投影与相邻独立 R3 严格报告一致；这里保留完整 15 不交立方群轨道覆盖256高模。

## 严格密度
R3 Taylor 密度方法移植 R4 的 D2≈34.13，过宽，保存为 DENSITY_TAYLOR.json 而未用。使用已验证的正 hat covariance staircase BL 积分；这里5层支持分别256,250,146,56,18，其协方差增量逐模式 exact telescoping。Gaussian quartic log ratio 归一化分母以严格 Jensen exp(Eν log ratio) ≥28.332020408436946（区间下界）付款；无拟合或抽样误差。正核的 2阶 interpolation 上界、尾部归一化上界、向上固定点 NTT/CRT 精确卷积，逐层5点整数直算检查。实际二进制 r,u,m 全部匹配。D2≤1.121298128348，CV≤.507256831040；D4≤1.236079836293；D6≤1.360447313049。各自完整日志与 JSON 保留，不使用 R5 的 Z 常数。

## 弱系数成分
同一 R3/Hodge 结构，令 δ 为 negative Gibbs divergence、A=−Lp，a'=δY，b=δZ，K=C_new+<a',A^{-1}b>。采用完整保守乘积误差 ≤||Y||||Z||，不依赖 signed cross 疑难。高 a 真实范数 .126864150/.126978647、低 conditional Q r_b .027846520/.028652250，平方合并；b 真范数上界 .328321257/.312919973/.260051635 加严格 native-rate 误差。真实 C_new ideal-rate 区间 pair2[-.208757535,-.138236698],pair4[-.222150792,-.161659278],pair5[.335204712,.399858018]。Gaussian Poisson control exact binary，守卫 overlap 的 SD 上界 .069511963/.059626120/.063728374。实际 binary camera Wdiff 也同时付给 C 与 b（C bridge 以更保守的 D2<40 上界转移）；native 全群直接 fixture、精确 Hodge antisym 和 rate divergence 证据在 ledger。

|冻结控制根| pair2 | pair4 | pair5 |
|---|---|---|---|
|0|[-.251401324,-.095592909]|[-.262794195,-.121015875]|[.301428078,.433634653]|
|1|[-.251495490,-.095498742]|[-.262883944,-.120926125]|[.301353492,.433709238]|

六项严格符号排零，最小余量 .09549874。旧数学规则的 pair 符号不稳定是原高方差直接积分诊断，而非更强严格证书的矛盾。没有增加物理数据，不等价于主动固定驱动 KL、θ>0 或 Gate D。

## 重现
先执行 density_hat.py (2,23/10,1/500),(4,3/2,1/500),(6,1,1/500) 得各 Dp，合并 DENSITY.json；编译两个同源守卫 native 脚本，r4_prepare.py C、r4_low.py、hodge_coeff.py、hodge_rate_bridge.py；./a_full_orbit_blocks REPS.txt A.block > A.json；i=0,1,2 逐一 ./hodge_product_blocks HODGE_B$i.txt > B$i.json；r4_finalize.py。依赖 SHA 清单保留。全静态数学，没有 Git 写入。
