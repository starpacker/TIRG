# ROUND 60 — 原实际隐藏残余力的独立 holdout，及负曲率筛查经解析控制复审

2026-12-31 07:24–07:28 Shanghai。Gate D OPEN。只用已批准的 R4/R5 原零场静态归档及实际已发生 Gaussian 创新。没有新的物理方程积分、采样、方向电影、确认集或协议更改。续 R47/48（全链 holdout 和 exact finite-step martingale 降噪）与 R56–59（同一原随机创新的已知矩控制）。

## 1. 独立整链 holdout 与精确 Gaussian 参考平方

对原真实 full b_q 及单变量 q，用另外 3 条链训练固定 degree1/3/5 多项式 p(q)（普通最小二乘 drift 或基于一阶分部的 score fitting）；留出一条完整链。固定训练结果后，heldout 的真实风险 R_p=V E[(b−p(q))²] ≥ D=V E Var(b|q)，等号 p=conditional mean。这是总体风险上界，不代表有限样本点估计为严格上包。

构造原 R56 的 exact auxiliary Gaussian q'=c+y, A',G'，其中 q' 与 Gaussian 非零场二次量独立。令
b'=−τq'−q'^3/18−q'A'/6+aG'
（参考不含 C 仅是控制选择；实际 b 仍完整包含 C）。
EA'=Σ_{k≠0} v_k，EG'=Σ w_k v_k,
Var A'=2Σ v_k², Var G'=2Σ(w_k v_k)², Cov(A',G')=2Σ w_k v_k²（实 Fourier 自由度，每一共轭对两实坐标；v_k=1/(Rλ_k),w_k=K/(9R²)）。
由于参考独立 q'，令 u_p(q')=−τq'−q'^3/18−q'EA'/6+a EG'−p(q')，
E(b'−p(q'))² = E u_p² + E q'^2 Var A'/36+a²Var G'−a E q' Cov(A',G')/3.
同理 p=0 给 E b'^2。所需最高 10 阶一元 Gaussian 矩用标准正态下确定性 polynomial moment 精确公式，所有控制期望另用 **12 节点 Gauss–Hermite（对多项式阶数精确）逐项交叉复算**，相对误差<1e−10。初始较不稳定的 q 幂多项式展开与修正后的标准化展开全部派生数差<1.216e−7，采用后者。无人工调整候选度数或系数。原 seed 与实际 coarse q,b 的已发生创新重放核对照旧。

固定系数1的 R_p^CV=R_p^raw−V[mean(b'−p(q'))²−E(b'−p(q'))²]；控制估计可能为负，并不改变原期望目标，因为训练链与留出链创新独立。对 B=V E b²、V E p²、E p'、Λ=τ+E(q²+A)/6 采取同一参考的解析矩控制。原 q 协方差和 b 来自真实记录，未引入新动力学。对真实稳态，ROUND47 的 q 曲率差 Γ=2Λ−2B+D，有两个等价上界
U=2Λ−2B+R_p，
U_mom=2Λ−B+V E p²+2E p'。
真实连续稳态分部才推出两者相等；有限窗口控制半径与系统差均未严格结清。

## 2. 原 fine 数据，预先的 cubic drift predictors（其余完整归档）

|R,τ|raw R_p|CV R_p|raw U_direct|CV U_direct|raw U_moment|CV U_moment|
|---|---:|---:|---:|---:|---:|---:|---:|
|4,−.234|.02793|.03047|.01968|.03963|.04373|.04018|
|4,−.200|.02353|.02571|.01476|.03538|.03617|.03381|
|4,−.175|.02045|.02234|.01088|.03209|.03055|.02907|
|4,−.15625|.01831|.01996|.00804|.02965|.02641|.02556|
|5,−.234|.03553|.03326|−.10657|+.08316|.04993|.06260|
|5,−.15625|.02410|.02190|−.10598|+.06756|.03038|.04291|

原 R5 raw Direct 负曲率代理再次被这次独立 Gaussian control 逆转为正（前一轮 exact stopped martingale 控制已消去原负判决）。两种 CV upper 数值差深 −.02056、浅 −.02465，较 raw +.15650、+.13636 缩小但没有完全消除。R4 cubic CV 差 [.00055,−.00157,−.00302,−.00409]。

**不能据均值正判真实曲率非负**：R5 逐 holdout chain U_direct CV 深范围 [−.03974,.25419]、浅[−.06107,.23517]，仍有负值；U_moment CV 深[.03812,.09418]、浅[.01480,.07904]均正，但是真实 Γ 的上界方向，不能当下界。此前 R47 raw 负曲率不足以证明标量非 Markov；目前两条降噪路线一致认为该证据不可靠。

R5 cubic R_p CV 均值 .03326/.02190 低于 ROUND15 的真正 regular slow-slice 必需 feedback risk floor >.0356。深 heldout [.02760,.03737] 有超过 floor 的链；浅 [.01716,.02459]。R4 对照均值 .03047→.01996。**这是实际 finite-burn 风险只在量级上接近/偏低于 critical feedback 要求的诊断**；既未满足 true regular slow-slice 的前提，也未严格包围总体 D，更不能以这两个 R 排除无限尺度的临界点。degree5 及 score fitting 的负结果完整保留（R5 score degree5 过拟合后风险仍很大，无法取代预先 cubic）；未择优重定验收。

## 3. 三关判定

此前 R56–59 的四类实据——静态 χ、非零谱和时间偶时钟、静态真实 force ledger、有限时共轭响应——都显示所测原固定驱动窗口未见干净临界增长。R60 又提示实际隐藏条件风险尚不能提供强反馈，且违反真实静态 identity 的 raw 负曲率信号经独立控制变得不可靠。**Gate1 INCONCLUSIVE，不宣布不存在临界，也不宣布存在。** Gate2 原 R3 同盒连续五帧条件 IA<IB 已有严格条件证据；跨真正临界族未证明。Gate3 物理独立 z、θ、J²/Jp、奇异 EPR 未证明。无新物理积分、确认封存、不开 Phase04。

复算 `python risk_control.py /path/to/archived-static-dirs > RESULT.json`。SUMMARY.json 保留每质量/粗细/方法/度数的全集统计与 cubic 每条 heldout 结果、原 NPZ SHA；完整原生衍生矩可直接重建。原始轨迹、创新不上传。
