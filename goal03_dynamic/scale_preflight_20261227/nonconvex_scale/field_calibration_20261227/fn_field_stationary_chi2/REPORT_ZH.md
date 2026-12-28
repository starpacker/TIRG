# R5 χ2 尾部势与中心/外域完整残差 localization

**状态：真实 active stationary 的外域余项有严格极小界；完整参考 F norm 有严格界；真实 central EρF² 仍未解决。** 没有新增数据、确认、相机修改或 Gate D 结论。与上一包 fn_field_stationary_density 的径向熵障碍分离。

## 1. 二阶 transport

记 Q=U4，Q2=ΣK|X|²/2，a=u/3，β2 active 二次部。χ3=root 的特征势（C³）。令 f2=||∇χ3||²−β2·∇χ3（homogeneous4），χ2=∫₀∞ f2(x_t)dt，x_t=quartic gradient flow。χ2 为偶 homogeneous2。因 flow contraction power γ>0，j≤2 的复合 f2 导数积分收敛（j2 t^-1−2γ），故 χ2 C²。它消掉 v·∇Utail 的 degree4，其中 v=β−∇χ3−∇χ2，Utail=U−χ3−χ2；degree5 已被 χ3 消掉。用完整 G=∇Utail 作 B_tail 的 tangent projection，剩余 radial defect degree≤3，除 ||G||∼R³ 得 F_tail 有界（div B_tail=O(R^-2)）。

显式粗微分常数：beta2 bilinear B≤60.97458487，gradQ C≤143.0555556。Mahler product bound c_R≥2^-120：多变量 Laurent polynomials 逐变量 shift 后 degree≤10，逐变量 Jensen coefficient bound ∥P∥₂≤2^30 M(P)，乘性得 ∫φ²v²≥2^-120||φ||²||v||²。Variational J(t,s) ratio power γ=3 c_R/(2N)>0；常数2。CHI2_BOUNDS 给 χ3 grad 78504.8，Hess 2.4321e8，third 6.8509e50；χ2 value 1.11021e10，grad 1.37523e14，Hess 4.41974e94（分别按 homogeneous degree 乘 R²/R/constant）。这些是统一严格但极粗，不是实际观测典型值。

改进 value bound：
∫R⁴dt≤R0²/a, ∫R^-2||∇Q||²dt≤2 b4 R0² (b4=uN/24), 后式由 Q descent integration by parts 和 Q≤b4R⁴；Cauchy ∫R||∇Q||≤sqrt(N/4)R0²。Dχ3 第一项 ≤2B sqrt(N/4)R0²；第二项用 ∫J^T HessQ J≤1/2 和 ∫β2²≤22g²Kmax Q2/u，得 χ3 grad 系数 ≤**1514.91065912**。故 |χ2|≤**4.297185637e6 R²**。另 f2≥−β2²/4，所以 χ2≥−.1782000001 Q2（一侧界）。即使改进，粗上界要求 R≥24875.585 保证 |χ2|≤.1Q；不是实际最优 splice 半径。

## 2. 固定有限 splice 的全参考 residual

取 S=30000、2S=60000，ζ(t)=10t³−15t⁴+6t⁵，t=R/S−1 clipped 到 [0,1]。Ustar=U−χstar，χstar=(1−ζ) χ_sin+ζ(χ3+χ2)；Bstar 同插值 linear B 与 B_tail。
尾部 χ3≤.422137418385(Q2+Q)，且 |χ2|/Q≤.068754970185；由 radial Euler
〈X,∇Utail〉=2Q2+4Q+rR²−3χ3−2χ2≥.17 R⁴，
故 ||G||≥.17 R³。以 full tangent Btail=(G⊗v−v⊗G)/||G||²（按 covariant sign）消切向，degree5/4 cancellation 得 tail F uniform upper 2.6744e91（只作巨大 explicit bound）。其 derivative 包含 χ2 Hess；transition 使用 |∇ζ|≤2/S、Blinear Frobenius≤2gNR，∇Ustar degree3 上界，得到所有 R≥S **|F|≤3.301726e73 R⁴**。没有把这个 gross upper 当成真实 typical F。

参考 μstar 在 R≥S 势 Ustar≥.033 R⁴−5，由 Q≥uR⁴/24、χ3 tail factor、χ2≤.1Q。Lebesgue 原 μ partition lower：Z_U≥Z_G exp(−E_G[U−U_G])，exact Gaussian E(U−UG)=(r−m)Σs/2+u(Σs)²/8。Radial tail integral 用 e^(−aS⁴/2) ∫₀∞ R^(N+7)e^(−aR⁴/2) dR，Gamma explicit。得
log E_{νstar}[F² 1_{R≥S}] ≤ −1.336499999999874e16。
中心与原 sin anchor 完全一致。因真实被动 D2 及 Gaussian mgf，μ(R≥S)≤ D2(E_Ge^{R²})^1/2 e^(−S²/2)，normalization loss ≤ e^5 μtail，log ≤−449999991.6921586。将中心原证书 .395853667 与 outer 合并，以向外舍入，**完整 νstar 的 F L2≤.395853667**。此不是假定尾修正不影响 reference normalizer。

## 3. 真实际稳态的外域控制（不读 h）

R²=Σ|X|²，真实 |ε|≤1。积分分部：
2g∫φ|∇φ|²=−g∫φ² Δφ；
以 Young，上界 ΣK|X|²+g²Kmax M4/4。故
L R²≤2N+2|r|R²+2|H|R−(u/3−g²Kmax/4)R⁴。
V=e^{R²} 给 LV/V≤上式+4R²；R≥10 时≤−1，R≤10 上界 e^100(1+2N+100(2|r|+4)+20|H|)。非爆炸 invariant probability 下对 V 作 concave cutoff 后积分，严格 EρV≤该常数，log upper **107.591565810292**。因此
Eρ[F² 1_{R≥S}] ≤ Couter² (8/e)^4 Eρe^{R²} e^(−S²/2),
log upper **−449999549.524354**。这是实际稳态测度，不是参考替代；有效对所有 |ε|≤1 的尾部 drift（χstar/Bstar 随 ε 的对应系数可用 |ε|≤1 同样 gross upper；这里的具体 degree4 cancellation 及 F norm 为 ε=1）。

## 4. 未解决的定量熵预算

S=30000 是由全方向 coarse derivative bound 得来的数学存在性构造，不是实用 entropy splice。中心使用原 sin + linear B，指数矩虽因外尾截断变为有限，但在巨大中心半径会十分大；前包的 Fatou tradeoff 证明不能用此 S 粗算就宣称小 Ent。Eρ F² 的真实外域已严格 negligible；真 central Eρ F² 仍需有号 form/conditional density 或更锐有限半径的 χ2 导数与 LSI。即使有全参考 F L2=.39585，不能代入真实 Fisher 右端。所有结果保留明确负结论。

复算：python chi2_bounds.py；python chi2_sharper.py；python localized_residual.py。依赖上一包 entropy_obstruction 与 finite_drive reference moment certificate，实际参数均在代码中固定。
