# R5 b 第二 Hodge 部分 gauge：degree2 / degree4 feasibility

原 true Gibbs 冻结模型；不新增物理采集，无 Gate PASS。只移除原 Hodge Z 的 degree2 或 degree4 Gaussian solenoidal component。对 selected degree n，U=(−L_G+diag λ)^−1 Z_n，B2=dU，δνB2=Z_n−Z_grad。任意固定 α，Z′=Z+α[Z_grad−Z_n+B2ΔG]，δμ Z′=δμ Z exactly；同原 tiny binary camera-rate bridge 另付。自然 α=1 不使用物理数据或 held 选择。低分量可能非零，不能把旧 high-only cross 格式直接复用到新 gauge。

独立 rational Fourier toy (5 modes) 对 degree2/4 的 exact projection identity 及 raw-Wick product 与 streamed partial matching equality 全通过。实现不构造 dense full B2：逐 Z term 的 U derivative 两个 antisym contributions 直接累积 mean-field、cubic r2/r3；degree2 的 r1 exact expand，degree4 的 r1 pretrace norm（自由 pair charge block）。r0 由正 Fourier S3(l) 卷积与 B2 HS norm 价格支付。另对 r0/r1 已存在 sparse vector support 的 monomial coefficient 进行 exact signed query，把其 lower variance 从 unresolved orthogonal remainder 扣除（不扩展缺失高维支持）。所有真实 Gibbs H−1 bound 以已严格 density p4/p6/p8 与 Gaussian charge block auxiliary fourth proof。未知残余 block mass 采用 conservative total norm（不假造 block 分布）。

原 b pair2 H−1≤.527531441。degree2 gauge main Gaussian L2 .226156581, L4 .970557472，但 unresolved r0 price 导致 strict H−1≤.535009429。exact overlap query 后 strict .531109341，仍未改进。degree4 gauge main L2 .188224833, L4 .884020990，未做 signed overlap 时 r0/r1 price 导致 .595965039，亦失败。进一步 sparse overlap 结果见 PARTIAL_GAUGE_BOUND.json（逐组保留原上界，失败不更换物理目标）。

## Signed cross 的 zero-mode C-style scalar control 诊断

Gaussian Q=<a flux,b flux> 的 zero :x²: projection coefficient 可由 fixed raw polynomial 对 s0 covariance derivative：same degree matching 中协方差 mass 导数，加双方各一次 internal zero-pair contraction（degree差2）；独立 rational 1D Wick n,m≤8 全81项 exact derivative audit。实现对 pair2/root0 与 pair4/root0 的 exact guarded source coefficient match：c0=.00720347862131534 与 .00244751423134925；可消除 Gaussian variance 2 s0² c0² 仅1.2273858687e−5 /1.4169255353e−6，对比原 mixed cross SD²≈.0162/.0141。即使不支付真实 generator perturbation 也几乎无改善，因此不实施此控制为严格改进，不改变原 signed cross interval。


## 末次收口（严格 upper 与父确认停止）
Weighted exact B2 energy r0 + exact conditional cubic charge L2 ratio ≤.190459849进一步降低价格。pair2 degree2 H−1≤.527515513、degree4≤.527001154；相对于原.527531441仅微弱变化；pair4 degree4≤.508923019（父主线另已通过）。这些 gauge 可能带 low 支持，未经重做 cross 不替换旧 b flux。
Double Stein scalar representation S 有 exact operator identity S−Q=sum δμ divergences，系数 exact binary；root0 joint C+.5S Gaussian SD≈.501（明显更差，父报告独立），故保留负结果。Single-high variant 同样 exact expectation identity，但最终没有使用。直接 original-Q/C sparse Wick covariance join 的 rational toy 12/12 passed；父确认已有更强 t=.6 正组合 upper后停止计算（C_Q_COV_ROOT0_D4.log 保留最后 partial operation trace；未输出全 covariance，严禁把部分值当证书）。固定 t=.6 正组合 final proof 单独见 JOINT_FLUX_REPORT_ZH.md。
