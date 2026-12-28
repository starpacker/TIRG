# 原始 MH 四步/准备：密度严格改进及 Poisson 试探开发

独立研究 agent 以四顶点 Wick 多重图、exact CRT 模13³卷积计算中心化 density exponent 的四阶矩。13 类图，93 有标签配对，49 个辅助 Gaussian 精度、23 个目标参考精度；辅助 prime、纯二阶 χ² 累积量及39项全图小对称谱 toy 核验。原 Gaussian K+1.8 density CV 严格上界从 .673353342 降至 .3509560911962083。对接受源 T，允许选独立比较 Gaussian（期望同一物理 μ），不更换其他余项的既有 Gaussian 源。使用 c2.3 得静态下界 .0016264908610172453；余项原严谨公式、密度转移采用更紧 K+1.8 CV。原实际真门、冻结标签、真实非线性误差全部照付：**J/h≥.0010187796292334763（原 .0000588541）**；四倍参考 J 下界4.0751185169e−6。仍是 reference damping exact single-edge ×4，不是实际 K^4 证明。signed density projection 仅少量改善未接受静态均值；真接受成本待收紧。

严格 H^-1 源：ν1.8 exact force squared Wick 24181 raw coefficients, mean7.2881861771, variance3.6554192396, μ force² upper7.9591844172；E accepted t_f²≤.0039795922086，S_Hminus1≤.0892142613。n=48/52/56/60 实际 H_n L2 上界 .397986/.414107/.429636/.444635（真实被动 K 的 [-1,1] 谱滤波及单变量外向格），不是 Gaussian K 的 H_n。另见 MH_WEAK_B_PREP_SPECTRAL_HMINUS1_ZH.md。

## 非严格开发
冻结8351完整群 F 多项式，以参考 ψ=(I−K_G)^−1 F，参考 F L2=3.4347145e−5, ψ L2=.000664287。两512节点数学源真 K 残差反向双条件 cross L2显示4.176e−6/4.391e−6；Jensen 公式代入9.303e−6/9.538e−6；参考 terminal 的 signed source 约−3.88e−8/+1.09e−7。均非总体证书。
- 直接实际 Galerkin D 逆：控制1非法，.75合法；Poisson residual 增至1.061e−5/1.098e−5，拒绝默认。
- 独立训练2048、验证512节点，以固定 ridge 网格优化真实条件残差，围绕 Gaussian ψ。验证选1e−6，独立第一根 cross L2~2.464e−6 vs Gaussian ~5.060e−6；第二根负 cross（有限数学积分误差，不是零残差），两根 Jensen L2由~6.89e−6/6.96e−6降至~5.09e−6/5.30e−6。仅试探，不代表严格总体门槛。
- Mass/reference family b=1.2...5 只选4.0；独立 cross 第一根改善，第二根近似不变，Jensen 远大于精确参考 coupling。无强证据。

下一步依据 H^-1 lemma 和 F_trial−(I−K)ψ 保护总体矩，同时先付 signed source terminal。独立 agent 真实 K 残差 bilinear 恒等式：<(K−d)a,g>=(1−d)<a,g>−.5 Eμq[Δa Δg]+.5 Eμq[βΔaΔg]。符号保留前两项，后一项以实际 β²≤.00883191 与两个小差量的积定价；应用于双试探 D_i/G_i，不使用 J 全范数粗乘所有传播残差。初步独立 deterministic 一阶静态 correction −3.46e−7，动态门另付（非完整四步”). 原初态五帧弱 KL、完整四步准备与跨尺度 Gate D 未通过。
