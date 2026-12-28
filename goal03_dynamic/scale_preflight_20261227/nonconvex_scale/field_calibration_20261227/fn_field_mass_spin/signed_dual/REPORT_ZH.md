# R5 dominant triad 的有号双变分路线与二次 Hodge gauge

**状态：新的真实被动双残差范数改进；实际 stationary score 符号仍未严格认证。** 原 dominant triad/相机/物理参数不改变，不采新物理。该工作不再重复 μ0 的高阶 Taylor bounds。

## 1. exact signed dual control 与 calibration

A=−Lμ，χ_ref=A^-1δμB_ref，真实 uniform calibration χ_cal=P⊥χ_ref，其中 P⊥ 是实际 L2 中对 x0 的正交删除。χ_ref=χ_G+eχ，A eχ=δμY（原 Hodge residual）。固定原 dominant G，ψ=A_G^-1 G 无零腿，故常量 Hshift e0 与 ∇ψ 配对严格为0。令 b=G−Aψ=−R，b1=−R1 x（已知线性项），bNL=b−b1；因 Eχ_cal x=0，
 K=E[B_ref·∇ψ]+E[(P⊥χ_G)bNL]+E[(P⊥eχ)bNL].
联立 true Gibbs Hodge 的 weighted solenoidal term 与梯度配对为0：
 E B_ref·∇ψ+E χ_G bNL = E C，
 C=χ_G G+Y·∇ψ+R1 χ_G x。
因此 exact
 K=E C−(Eχ_G x/S0) E[x bNL]+E[(P⊥eχ)bNL]。
这是真实际 μ 有号 variational scalar，不是 Gaussian reference 代换。

joint_scalar.py 对 χ_GG+R1χ_Gx 用 exact rational normal Wick products，Y·∇ψ 用 rank3 append/低阶 contractions；degree6 rank3/0 counts 14900/248442。混合 rank actual density-CV transfer 后 E C interval **[−.000533127293,+.000579058522]**。degree6 variance 6.62594e−7 dominant，signed joint scalar 仍不够。calibration_cov.py 对 χ_Gx 做 actual binary Poisson control，Eχ_G x interval [−.029093142,+.005156748]；E[x bNL] [−.000377821,+.000377821]（exact rank×x，Gaussian mean0）。S0 true lower .30290375998，calibration cross fee≤3.628873e−5。保留这些 actual 费用，不将 calibration 当作无需支付的常量。

## 2. 第二 Gaussian Hodge projection：实际 reusable norm 改进

Y=Y0+Y2+Y4，Y2 的 covariance-normal coefficient
 Y2_p(t)=−ell Σ_{l∈distinct(t)} C(p,q,l)−u/2 mult(t)Σ_l C(p,p−l,l)s_l，
 C=2g(Kq−Kp)/(λp+λq+λl)。
逐 neutral triad w，对 Gaussian divergence 的 scalar coefficient Σ_{k∈distinct w} λ_k Y2_{−k}(w−k)，除 Σλ 得 v2 potential；G2=∇v2，S2=Y2−G2。B2 covariant antisym degree1=(∂l S_cov,k−∂k S_cov,l)/Σλ。rational y2_exact.py 利用完整 cubic orbit 计算 20,710 triads、117,996 B2 coeff，逐项 exact δνB2=S2 和 orthogonality 检查。Gaussian Y2 variance .01682344955535，gradient .01272533371780，solenoidal .00409811583755（75.64% gradient）。v2 potential Gaussian E[v2 G_dom]=−2.89029904595e−5，约抵消原 χ_G G 的58%；不能忽略。

真实 μ 下第二 gauge：
 Y−∇v2−δμ B2 = Ynew = Y0+Y4−B2D，
 D=∇U−λX。新增 χ_trial=χ_G+v2 后，A(χ_ref−χ_trial)=δμYnew exact。y2_residual.cpp 全515 modes/27 cubical reps 重算 degree0/2/4；original 与 correction 独立 abs-mass add，守恒舍入 guard 不使用可能抵消的 combined coefficient。YNEW_BOUND:
- degree2 variance ≤.000015769436929（原 .01682345，几乎消掉）；
- degree4 variance ≤.016467887602014；
- Gaussian full L2≤.128388760192，L4≤.168227920143；
- actual true passive L2(Ynew)≤**.181913413087**（D4 interpolation，原 .273907074，下降约33.58%）。
这是严格实际被动 norm bound，可以供其他 dual source 复用；不是静态/有限lag response PASS。真实 eχ_new L2 由 actual binary gap .756762654202 得≤约.209，仍无法用绝对 norm 支付 bNL .0019107。

## 3. 实际旧数学规则的 signed Galerkin diagnostic

nominal_galerkin.py 只重算已有两套 512 节点 passive Gibbs deterministic/scrambled Sobol 数学规则 ROOTS 202612281701/02，不买物理轨迹。12 个 trial basis：x,x³、ψ_G、Gaussian inverse R3、χ_G/v2 shell splits (18,45,90,225)。普通 Dirichlet Gram 与真实 B/G source 在 train root 求解，另一 root held evaluation；真实 passive A 以原 Fourier quartic drift，calibration 仍按 x mean0。结果仅 nominal:
- train701→held702: direct χ estimate −7.56994e−6，dual-corrected +3.32302e−5，ψ residual RMS .000804935，χ source residual RMS1.33645；
- train702→held701: direct +3.51821e−5，dual-corrected +1.54749e−5，ψ residual RMS .000877824，χ source residual RMS1.32958。
normalized Gram min .0674/.0692，非奇异。两 corrected 正但 direct 不稳定，数学 integration 无 directed error，因此无 actual sign claim，不替代任何 strict result。

## 4. 下一步明确需要的 signed 目标

若真实 K margin 如 nominal 较小者 ~1.55e−5，需要 total directed uncertainty <该值。当前：
- actual signed C mean radius ~5.56e−4（degree6 joint scalar 是主要阻碍），需对 χ_trial=χ_G+v2、ψ_trial 的 **联合 scalar expectation** 作更锐 directed actual Gibbs treatment，而不是分别 absolute norms。新 trial 对 C 增加 v2 b，未算其实际 full scalar variance。
- calibration covariance fee ~3.63e−5 已接近/超目标，需实际 signed covariance cross 更锐。
- 新 Ynew high-only flux fee 在 cut0 约 .1819134×.00020074=3.65e−5；原 signed Gaussian Y cross 约−5.57e−6 仍须 actual transfer。
- 真低 conditional residual correction 已证 L2≤.001828939；即使新 eχ norm .209（而非原全 χ .533），粗 fee 仍 .000382。决定性需要 **Eμ[(P⊥eχ_new)(Eμ[bNL|x]−低线性/立方 proxy)] 的 signed 直接 bound**，不是再放大普通 HC 高矩。现有 Taylor 路线已严格失败。
没有足够 promising 的严格小误差闭合，保留本轮 norm 改进和 nominal signal，停止同类粗范数迭代。真实有限驱动、实际原相机/lag、RG 匹配、Gate D 不变。

## 5. 可复验数据封存

源归档包含 small reports, full YNEW charge blocks 和 generated-table manifest。大的 JOINT_SCALAR_RANKS.txt、B2_EXACT_DECIMAL.txt、V2_POTENTIAL_DECIMAL.txt（及近似投影诊断 B2_COEFF.txt）独立 GENERATED_TABLES.tar.xz SHA112f61634713228bacd466b35b3317ab07c366cef57a9004b129be230486d637（2.1MB），GENERATED_SHA256 逐文件。所有 exact rational 生成脚本可复建。

复算：python joint_scalar.py；python calibration_cov.py；g++ -O3 -std=c++17 y2_projection.cpp -o y2_projection；./y2_projection；python y2_exact.py；g++ -O3 -std=c++17 y2_residual.cpp -o y2_residual；四个 reps ../../fn_field_finite_drive/REPS0..3.txt 对应 YNEW0..3.block/json；python merge_ynew.py；OPENBLAS_NUM_THREADS=1 python nominal_galerkin.py。依赖 upstream native rank overlaps/actual density gap 和原被动数学规则，不新增物理。
