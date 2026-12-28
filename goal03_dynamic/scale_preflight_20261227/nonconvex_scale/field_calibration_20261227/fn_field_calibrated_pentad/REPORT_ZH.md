# 独立共轭场校准分支：真实静态物理 pentad 与 rotated B predictor

**只读既有 R3–R5 各两根无序静态场，零新物理、零确认。名义有限样本诊断，不是总体严格区间、完整 KL 或指数证明。** 不将原零场分支的严格负区间或 density radius 移植到本分支。原目标、控制词菜单来自独立 `fn_history_original_typical/pentad_control.py` 及 `overlap_projection.py`；原物理参数与系数均不继承。固定同一物理 pentad (T=\Re[X_a X_e\bar X_b|X_b|²]\)，a=(1,0,0), e=(0,1,0), b=(1,1,0); c=(1,2,0)。原 controlled family 关系仅用作源数学设计，不替代真实校准分支。

对每根固定实际 r,H,u,g，用原 native full state untamed 连续 drift 的数学 L，不启动任何 step。参考质量 m=2.9078145815721927、零均值；Wick expansion (T=T_5+2s_bT_3)，ψ=T5/Σλ+2s_bT3/Σλ，L_G ψ=−T，实际恒稳才有 E(T+Lψ)=ET。额外五个原源独立选定的 Wick control words 的实际 L，系数只用另一个 root fine 最小化方差（固定 ridge），不筛目标符号。完整 signed-permutation cubic orbit 48 元素在每一状态先聚合，不当独立样本。旧数据仍有限 burn、有限 δ，L 对真实连续恒稳均值零不保证旧根；故全部结果仅名义。

## 主要结果（fine，括号为4链间名义标准误，非置信区间）

|R/root|raw pentad T (µ)|Poisson T+Lψ (µ)|crossfit T (µ)|controlled rotated B ell ×10³|
|---|---:|---:|---:|---:|
|3/1131|−14.60 (35.27)|3.320 (4.461)|5.781 (1.364)|−1.829 (.072)|
|3/1132|29.10 (10.95)|5.022 (2.232)|3.074 (1.351)|−1.704 (.084)|
|4/1141|−33.15 (14.24)|3.314 (5.162)|2.818 (2.887)|−1.744 (.292)|
|4/1142|−.103 (28.14)|9.559 (1.331)|2.629 (.602)|−1.772 (.163)|
|5/1151|−24.32 (19.82)|9.092 (3.972)|1.446 (3.480)|−1.606 (.222)|
|5/1152|5.081 (13.45)|.180 (1.905)|−3.636 (3.669)|−1.455 (.164)|

R3 控制后两根同正，方向与**独立原零场**理论严格负区间相反（不能合并）；R4 两根点估计正但根1141不分辨；R5 根反号且均不分辨。粗细步的配对同根数据均保留。此是重要负结果：不能给一个跨尺度和跨物理校准通用的有号 p。

## 旋转 B 原物理 predictor 配合

(Q=X_eX_b, W_A^*=X_a\bar X_b²\)，T=Re(Q W_A*)；(\ell=E\Re[b_c\bar Q]\)，c 方向与 Q 分离，真实恒稳下 score-free current pairing。Gram G=E|Q|²,Wpower=E|W_A|²。ell 采用原源另五词 actual L controls，仍另根拟合。所有根 ell 均名义负。原固定 A/B old static low current witness 的 B/c phase numerator（S 标准化，非同一 orbit/controls）R3 −.418±.855，R4 −.779±.648，R5 −2.416±1.195；本新 orbit controlled ell/SaSbSc 根范围分别 −.202/−.188, −.193/−.196, −.177/−.161，稳定负，但幅度与旧单方向高方差 estimate 不同。不能将不同估计方法差异称为物理尺度律。

|R/root|signed p=T/sqrt(G Wpower)|projected ell*T/G (µ)|
|---|---:|---:|
|3/1131|.005159 (.001326)|−2.852 (.832)|
|3/1132|.002513 (.001172)|−1.340 (.652)|
|4/1141|.002103 (.002110)|−1.139 (1.052)|
|4/1142|.002120 (.000504)|−1.142 (.329)|
|5/1151|.001046 (.002565)|−.539 (1.254)|
|5/1152|−.002964 (.003109)|1.330 (1.440)|

Ratio uncertainty chain jackknife，非严格概率。完整 per-state moments 同六原收据哈希在 JSON/NPZ，且同时保留 raw direct ell、G,Wpower、pointwise product T*ell、三个 B phase components。`MATH_WICK_FIXTURE.json` 在纯数学 OU states 验证普通 pentad reconstruction 残差2.95e−19；T3/T5 generator eigenresidual 1.11e−16/2.78e−17。没有实际物理路径，因此不能检验原 h=.004 五帧 KL、真正 steady covariance、Jp 主导或 θ 差。Gate D 未通过。
