# R5 有限驱动参考态的真实零模抵消：条件均值锚与严格密度比较

仅数学参考态，不是 actual active stationary density，也不证明实际 finite-drive KL。实际冻结 H,g,r,u 与原相机不修改。零模 x 与全非零 Fourier 高变量 y；真实偶被动 μ0。

物理主动零分量 β0=H+gΣ_{k≠0}K_k|X_k|²。H≈−7.70473 与主动均值抵消量级 +7.71，不能分别作绝对值。以 Ψ(0)=0，Ψ'(x)=E_{μ0(y|x)}β0，定义参考态 μΨ,ε∝e^(−U+εΨ(x))。条件高分布完全不变，零模式 residual β0−Ψ' 严格条件中心化；不是将 H 独立吸进势能而留下巨大反向主动均值。Ψ 奇（其导数偶），对任意 |ε|≤1 的归一化≥1。

## Conditional virial and directed local comparison
高平衡积分分部给
Σ K E|y_k|²=N_high−E C，
C=(r+u x²/2)||y||²+u x/2∫y³+u/6∫y⁴。
C 的高条件 Gaussian 均值与二/三/四 Wick chaos 方差用精确卷积计算。逐 x 条件 Gibbs L² 密度经正核 Brascamp–Lieb staircase 和 directed hat/NTT 定向估计。因此 conditional Ψ' 可真正严格定向：

| |x|区间 | Ψ' interval |
|---|---:|---|
| |0–.25|[.00692149,.05751613]|
| |.25–.5|[−.00915671,.05395077]|
| |.5–1|[−.07572927,.04335054]|
| |1–1.5|[−.19886569,.00319657]|
| |1.5–2|[−.42594745,−.05149608]|

正负随 x 的改变是均值条件化后的结构，不是从实际主动样本拟合。外部大 x 的 BL 松弛很宽，故不虚报全域局部同等精度。全域 virial：C≥r||y||²+u||y||⁴/24，给 Ψ'≤.477118721。通过条件强凸性，E||y||²≤S_r；平移确保高模条件均值零。Cramér–Rao E yyᵀ≥(E Hess_y U)^−1 则给 Ψ'(x)≥H+gΣK/(K+r+u(S_r+x²)/2)。积分显式 arctan 形成全域 Ψ bounds。

## Reference density
将区间 Ψ' 与全域 arctan 界整合，偶被动 μ0 已证 D2 Gaussian 密度比较。中央对 cosh(pΨ)−1 作 Gaussian Cauchy，尾部由真实 quartic potential 和旧 Z_lower 用有界 determinant、tangent 精确积分。所得 **||dμΨ,ε/dμ0||p** 上界同时适用 |ε|≤1：
p=2 1.0076397084，p4 1.0164355390，p6 1.0315814836，p8 1.2177094169。
这一结果把大共轭场误差变成很小的确定守恒锚修正。单独 H 的参考尝试 D2≈2.219×10^9，完全不实用；粗全域 virial 密度比较同样太松，均作为负结果保留。

另一条 **bounded full Gaussian χ** 采用奇饱和，精确计算 |χ_clip| 限与已验证 Eμχ² 后，p2 density 相比 μ0 可≤1.06879（M1,Δ.25），但剪切引入的源项必须另付费。不可把密度小等同真实 active score 或 actual stationary residual 小。下一步联合这类 reference 对实际非可逆 anchored diffusion 建立定量残差桥，而非直接宣称 actual KL。

复现：conditional_zero_anchor_bound.py 3 23/10 1/500；zero_anchor_virial.py；zero_anchor_moment_tight.py；bounded_anchor_comparator.py。输入 exact frozen binary，旧 D2/Z_lower 来自先前严格证书。未新购物理采样。
