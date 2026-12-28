# 回到主物理问题：实际同一固定点的 Jp 支配需要证明什么
现在真实 A/B 在 R3–6 的 conditional visible currents 非零，有限 R 充分短帧距 I_A,I_B 都是 Θ_R(h²)；非微扰物理 parity reference 与实际 tail 已严格建立。但这些均为有限 R 定性证明。此页将真正临界目标转成可核查的充分条件，防止将扩展更多有限装置当作 uniform exponent。**不是 Gate D PASS 或修改验收**。

## 1. 与已有 active Model A RG 的区别
[Caballero & Cates, PRL 124, 240604 (2020), arXiv:2002.02281](https://arxiv.org/abs/2002.02281) 对 active Model A 的 ε=4−d 一圈 RG（Eq.11）给两 gradient couplings λ 与 λ+κ1 的不同流：在其约定 z=2+O(ε²), χ=(2−d)/2+O(ε²)，下降 exponent 分别
 ω_λ=1−ε/6+O(ε²),  ω_J=1−ε/4+O(ε²).
这是 perturbative result，并且该文处理的是全场 EPR 的 composite operator scaling，不是有限带噪相机映画 KL。Ising scaling dimensions 同阶 Δσ=1−ε/2+O(ε²), Δ_E=2−2ε/3+O(ε²)，二者差=1−ε/6+O(ε²)。因此一圈 λ 指数与 p 设想吻合，但绝不能把 λ=p 的 physical RG matching 当已证明。

关键危险：若 pure J² 本身可见，其幅度指数 2ω_J=2−ε/2 比 mixed Jp 的 2−5ε/12 更慢，反而支配 A。之前真实 finite-drive pure-odd stationary reference 的 all-history A 精确不可逆效应为零，提供了**严格排除 pure J-only 族的机制**；只要 coarse/block readout 保持 parity，此 law equality 在任意后续数据处理下保持，不需要 coarse process Markov。真正实际 physical path 还需证明其 difference from pure odd reference 的 leading non-redundant parity-breaking field 确实是 p（而不是其他更慢项）。这才可能给新的 observation-specific information exponent，而不是重复全场 EPR (2mω)。

## 2. 物理相机 p 是相对固定观测的 operator coefficient，不是纯坐标
在真正同一个 Ising fixed point 的 physical scalar observable expansion，假设
 φ_phys=Aσ σ+A_E E+更高 operators（identity 不进入原 nonzero Fourier camera）。
以 spin normalization 后，p_R=(A_E/Aσ) R^{−(Δ_E−Δσ)}，如果 A_E 非零、此 expansion 在真实固定物理 drive 的路径族一致成立，且 energy primary 确实 leading visible parity-even correction。这条 scaling relation 来自 operator dimensions，不从 bare Cole-Hopf λ推断实际 A_E。完整坐标变化连同 dynamics, stationary law, detector 重新表达时 exact Ward null；物理相机固定时 relative overlap 才有意义。已有 actual Gaussian stationary physical energy overlap、真实 finite R A/B tail nonzero 与 hidden-triad counterexample 只提供前置约束：全场 p 非零不保证 camera dynamic projection 非零。

竞争 fields 必须审计：残余 relevant magnetic scaling field；even energy descendants/other local operators；动力学 noise/mobility、memory 和时间采样重整化；κ1, λ 的物理 observable quotient 与 pure coordinate gauge；任何更慢 parity-breaking correction。A 的 exact pure odd reference annihilation 只能排除 pure J axis，不能排除这些真正物理 perturbations。

## 3. 实际 calibration 具有 Schur complement，不能误当物理 p 主导
设 h_R 为 quotient 后 dimensionless relevant magnetic scaling coordinate（不是 raw H_R），t_R 为 thermal coordinate，p_R 为上节 physical energy mixing。实际 zero-mean/ξ/L calibration 不是独立任意参数。假设固定点附近 normalized **physical** mean
 m_R=m_{h,R}h_R+m_{p,R}p_R+o(|h_R|+|p_R|), m_h→nonzero.
即使真实物理 mean 精确0，也可能给 h_R=−(m_p/m_h) p_R+o(p_R)，而非 h_R=o(p_R)。原因 physical observable 可能已经混入 even energy 和 center offset。若 only tolerance δ_R，需 δ_R=o(p_R) 或有专门的 projected null-control；固定 .01 tolerance 不自动保护渐近 exponent。常数平移虽不改变原 camera 读数，真实 uniform field 与 local quadratic drift 的 Ward rank reduction 必须在 physical operator quotient 中一致处理。 
对应的实际 A mixed signed bounded movie contrast 若为
 Δ_A=J_R [p_R a_R+h_R c_R]+o(J_R p_R),
则沿真实 calibration 的有效系数为
 **a_eff,R=a_R−(m_p,R/m_h,R)c_R**.
即使单独 a_R 非零，也可能发生 calibrated cancellation。这是 physical matching 必须独立检验的 Schur complement，不是从 Gaussian nuisance test 可自动推断。一个更稳健的证据是 actual detector test 对 h-type direction 精确 zero、对 p 非零且有 uniform margin（现有 Gaussian source-only rank isolation 只是锚点）。thermal tuning 在 parity 下可能偶，p,J 对 ξ 的一阶影响可消除，但实际 scale variable 的有界/收敛需证明。不可用“已有均值接近0”的 finite burn 名义点直接代替 uniform relevant-field tuning。

## 4. 无需 DQM 的严格同预算 full-KL 充分条件
设真实白化 movie latent difference σ_R=ν_forward−ν_reverse，实际 Gaussian detection convolution 给 density difference p−q。若在同一已验证 time scaling 上有：
 B: bounded reversal-odd fixed test |Δ_B|≥c|J_R|;
 A: bounded reversal-odd fixed test |Δ_A|≥c|J_R p_R| (经过上面 calibration quotient)，
且完整 detector density 有 χ² upper 分别 O(J_R²), O((J_R p_R)²)，则 Pinsker lower 与 KL≤χ² upper 直接给
 I_B=Θ(J_R²), I_A=Θ(J_R² p_R²).
不需先证明 KL 二阶 DQM expansion。在 |J_R|~R^-ωJ, |p_R|~R^-(ΔE−Δσ) 时，实际 (	heta_A-	heta_B=2(ΔE−Δσ))。其中 30-dim full movie upper 必须控制余项和 tails，不以单个有利见证冒充上界。
协作给出精确的 Gaussian detector positive-kernel χ² price，反向latent 在固定白化球质量、加权 signed moment square-sum 即 suffices；实际均匀尾/投影待付款。真正固定物理滞时需要 τ_R normalization；我们现已在 R3–6 真 A/B 短时阶均为1，但该 finite-R statement 不足以推出 uniform coefficient，也不证明原 h=.004 的 fixed drive response。若宏观 lag shrink 并存在不均匀时间 crossover，指数仍可能改变。

## 5. 本阶段的严格交付/欠款
严格：实际 finite R A/B visible conditional current 非零、足够短 lag KL Θ_R(h²)、nonperturbative parity full-film identity、真 stationary log-tail Lipschitz、真实若干 high-sector uniform moment/row bounds、B 物理形状 known weak finite h part。真正未完成：actual finite-drive fixed h完整 KL、有效 p Wilson coefficient/field tuning/competing direction、实际 full dynamic projection 余项/尾、same fixed point nonperturbative RG 与 uniform time normalization。下一阶段只推进这些可证伪主项，不把增加有限 R qualitative response 宣称原 Nature 核心问题通过。

### 已有无序实际静态根不足以当作上述 uniform calibration certificate
逐个核验旧 authorized static snapshots 的 SHA256，fine step 的 normalized mean X0/sqrt(S0) 在 R3 两根 .13972/−.31220，R4 .11179/−.33361，R5 −.37788/−.14432；xi/L 各为 .27398/.25813、.30422/.21734、.27698/.30526。chain jackknife 误差较大，这些记录本来是有限 burn/finite-step 的 static drift diagnostics、不是独立完整 calibration acceptance。它们不能作为真实总体 mean 或 critical scale precise tuning，不能按其有利/不利根直接修改物理参数。另有原独立 calibration 记录，若正式进入新的 scale matching，必须使用一致的 frozen parameter/target 及独立验收，区分静态校准和 time-arrow data。此处仅作为缺少 uniform calibration 的实际风险检查，无新增样本。
复算 static_R345_critical_calibration_diagnostic.py/JSON（原无序 receipts）。
