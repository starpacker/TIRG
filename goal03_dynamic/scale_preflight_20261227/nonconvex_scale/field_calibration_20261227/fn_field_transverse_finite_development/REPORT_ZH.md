# 原 A/B 相机固定 .004：新的源端冻结 bounded development witness 与严格部分 Hodge 主项

**非原冻结验收变更、非新物理实验。** 原 transverse 短时优化 witness 在 .004 的 Gaussian reference 衰减至 10⁻⁹–10⁻¹⁷，其失败完整保留。此独立 development witness 仅用同原 A/B camera、同五帧、原 detector/gain、同工程 h=.004 的 Gaussian source algebra 设计并冻结，未读实际旧物理样本、未开确认集。只证明真实 passive μ 的 **OU-controlled Hodge 主项**，真实弱 P 和其全部 current correction 未闭合；有限驱动 ε=1 / 原 frozen endpoint / Gate D 均未通过。

## 1. Source-only freeze and all candidates

先固定 6 个反演奇整数 time contrast c（[-1,0,0,0,1], [0,-1,0,1,0], [-2,-1,0,1,2], [-1,-1,0,1,1], [-1,1,0,-1,1], [-1,2,0,-2,1]），7 个 λ=.3,.5,.75,1,1.25,1.5,2 和 6 个相位幅度倍率 .5,.75,1,1.25,1.5,2。原 A 两 endpoints + B 三 endpoints，合计1260 个候选，SOURCE_GRID.json 完整保留。各 ℓ=scale/[Var_Gauss(c·camera latent)+Var detector]^{1/2}。Gaussian exact insertion 自 −∞ 到末帧，包含 stationary preparation，沿用前报告公式；A Gaussian first weak order 全零的 selection 不等同 actual 高阶项零。

源端最大 B 绝对响应选择并冻结：endpoint2 (K=45), c=(-1,0,0,0,1), λ=1.5, scale=1, ℓ=1.3499407366813294, Var R=.5487450223817734, weak Gaussian ΔE=-.0005584721724081776。五帧均用 time mean，reversal contrast 只首尾，不增加观测预算。16 个 Fourier coefficients（每项纯实或纯虚），按 exact binary 数逐项绝对值之和小于 frozen normalizer 1/2^50，因此 |witness|≤1，无舍入越界。完整菜单及网格 FREEZE_SHA256.txt 在后续任何真实总体算式之前写入。

## 2. Actual passive μ 的严格 Q-controlled main （尚不是 actual full P）

A_p=−L_p, μ 原实际偶被动 Gibbs，P_t 为真实 reversible semigroup；Q_t 为 mean-field Gaussian OU，m=2.9078145815721927。弱响应 stationary forward−reverse exact 2Σ gaps∫〈U_P,V_s·∇W_P〉μ。V_s=δμ(B_ref+B2)+P_μ^sol Ynew；原 B_ref linear 2-form + 已认证第二 Gaussian Hodge gauge B2，真实 residual Ynew norm≤.181913413087。梯度校准不改变 solenoidal current。

只将 U,W 换为 Q 的受控主项：
C_Q=2Σ gaps∫〈U_Q,δμ(B_ref+B2)·∇W_Q〉μ。
真实 Gibbs IBP 将该项写成 2-form ×左右梯度，不需真实 reverse score 或 density derivative。Fourier physical B_{p,q}=2g(K_q−K_p) X_{p−q}/(K_p+K_q+K_{p−q}+3m)+B2_{−p,q} X_{p−q}。使用原 B2 exact rational table 40-decimal export（原相对误差≤1e−37，本次以2e−37 directed enclosing）及 actual binary g,m。符号与独立 Gaussian stationary insertion核对。

每个时间区间 U_Q/W_Q 是 exact Gaussian conditional char，乘积为线性多项式×char；Gaussian E[(l·X)e^{iζ·X}]=i l·Σζ exp(−ζΣζ/2)，二次 covariance 同样 exact。无须依赖任何已买物理样本。未定向 full orbit 数值 mean −.0005324519567097405, SD 8.4894747331e−5；不将该数作严格证书。

严格版 directed_hodge_main.py：在每 gap 用 GL6 正权重，P6 正根由有理数区间隔离，权重 2/((1−x²)P6′²) directed；共24节点全35-digit iv，完整 signed Fourier sum 后求每点 centered variance，时间 SD triangle（不用 orbit 优势）。区间内 analytically extend Banach L² integrand 至半径 R=.006 centered midpoint; |e^{-a(t-s)}| ≤ e^{-a(d−R)}, imaginary component ≤ aR times bound, Gaussian linear×complex exp L² 在每 gap 的 analytic disk 上界 4.3863794464,2.9970849830,2.9970849830,4.3863794464。GL6 exact for degree≤11, Cauchy Taylor bound ∥error∥₂≤2hΣ M (h/(2R))^12/(1−h/(2R))≤3.334389826e−7。Gaussian quadrature mean −.00053245195670974, SD triangle≤.000215451899737。用已严格的 D2≤1.205727436382、CV≤.673630945581，支付 μ transfer，含 quadrature remainder D2×error，输出 outward binary endpoints：

**True μ Q-controlled Hodge main ∈ [−0.000677989060186, −0.000386914853233].**

尚未支付 Ynew current projection 和 true P−Q. 不将此部分称为 actual finite-gap sign。

## 3. Actual current residual: signed Gaussian route 与限制

OU test vector Wtest =Σ∫(U_Q∇W_Q−W_Q∇U_Q)，其 full μ-divergence-free current pairing exact，选择减梯度不改值。Gaussian char covariance（4/8/12节点相合）raw L²=.01744075, full cubic orbit L²=.00503471, finite 6×6 translation/full orbit L²=.00486050。用 δν W Gaussian inverse form ∫ E[δν W(X)δν W(X_t)]dt，gradient squared .00001199967, orbit residual solenoidal L²=.00365358（time numerical diagnostic）。即使错误地只用 ν norm 不额外支付 μ density transfer，Ynew global norm product .00066465 也大于 .0003869。

为避免 global 515-mode norm，实际 Q test 仅六个 camera Fourier components。复用已审计 y2_residual.cpp，独立三 reps K9/18/45 输出 guarded Wick variance，按 visible legs 数分解（ynew_low_count.cpp）。每 mode total variance upper .0002389524/.0001459720/.0000424573，主要是无可见腿的 degree4 项。Gaussian conditional expectation exact Wick substitution 将 hidden normal words 消去；仅 camera words 得 Eν[Ynew·Wtest]=+4.0382616592e−7 (degree2) −1.8324498964e−6 (degree4) =−1.4286237304e−6，4/8/12节点一致。实际 μ hidden conditional 不能视为零。

进一步保留 hidden Wick degree 正交：d4−n_visible 与 d2−n_visible 同 hidden degree 才 triangle；no-visible legs 利用不同 output Fourier charge 正交、独立 Gaussian visible/hidden；其他项只对 visible degree 做 vector HC 3^{nvis/2}，用 Wp L4≤sqrt(sup×L2)。五个 hidden degree 分量 norm 估计：.000104063,.0000990283,.000233864,.000348624,.000102983，合并 L²≤.000455491, CV fee ≈.000306833，相较全部 triangle .000584761。**时间积分未 directed，故仅可行性诊断。** 即使完成直接 Eμ Ynew·Wtest，也只剩约8e−5 Pμ^sol 的 gradient correction 加 actual P propagation。Gaussian ∇projection Z 可用 A_G^-1δν W，δμ Z=D·Z，真实低 conditional correlation 与 high H^-1 仍未支付。不能把 direct Y 代作 solenoidal Y。

## 4. Actual P propagation: quantitative failure

R=L_p−L_G=−D·∇, D=∇U−ΛX, Q_t char exact. P−Q=∫P RQ；double insertion exact in prior report. 原实际低 drift difference Gaussian RMS .45342079/.43574566/.39560309, B+B2 low columns variance .000709773/.000560968/.000319874, full HS L²=.290589878. 以原 μ density transfer 和 Gaussian HC，actual P L² contractive, global Hessian≥r (r≈−1.98159), ∇P L² smoothing ≤(2et)^−1/2, ∇P L4 reverse Poincaré ≤exp(|r|t)/sqrt(2t)。逐 gap 装配 product、运输 amplitude 和 char freq，保留左右两个 single-gradient correction 及 double correction。普通 bounds 的数值量级（正时间 quadrature 未定向，负结果）single .00328466 each，double .36076185，总 .36733117。比所需 .0003869 大约3数量级，不可用 generic gradient propagation certificate。必须真正合并 signed first insertion inside Q scalar，进一步利用 high spectral/charge contractions 约束双插入；本报告未闭合。

## Artifact/dependency notes

Frozen grid/menu, strict main source/results/log, original kernel-derived low count outputs, numerical diagnostics保留。No new physical data, no actual system acquisition, no sign screening with old actual roots, no replacement of original acceptance. Exact B2 table / source is prior signed_dual packet, original menu previous frozen transverse file; hashes in manifest. No claims of actual weak finite lag PASS or RG exponent.
