# 随机真实乘子之完整 dressed inverse：条件迹均方集中 O(R^-3/2)

补充 tirg_actual_high_pair_conditional_concentration。该页的 O(R^-3) 方差只覆盖固定符号的中心两步 pair；实际内域逆依赖高随机场，不能把它当作固定 Fourier kernel。这里直接对**完整随机逆的归一化外壳迹**微分，得到一个较弱但真实的全回代方差界，无需 f∞、独立高相位或有限阶展开。

原被动 Gibbs safe high block 物理 ψ=X/√R，V=R³，给定低补集 L 后 Hessian≥cV。令 H(ψ)=a+α M_(ψ²) 为真实物理 Hessian 在安全域的乘法压缩（α=O(1)），任一数学掩码 I 位于安全域，H_I≥c0I，L_I=ι_I H_I^-1 ι_I^*。可含完整广域和固定宽度外壳 O⊂I；|O|≤C R²。给定低场的任意有界测试 T（不能依赖正在积分的高随机场），考虑
    F(ψ)=R^-2 Re Tr[T P_O L_I P_O].
这是全随机实际 H inverse 压缩，不是截断后的谱或低频乘法近似。

## 1. 完整逆的 Frechet 微分与迹密度

实际高物理坐标扰动 dψ 有
    dH_I=2α P_I M_(ψ dψ) P_I,
    dL_I=−L_I dH_I L_I.
令 Z_k=L_I e_k (k∈O)。将试探 T 与系数收缩后，
    |dF| ≤ 2α ||T||op ∫ |ψ dψ| n(x) dx,
    n(x)=R^-2 Σ_{k∈O}|Z_k(x)|²≥0.
对实复场转回实正交基，相同迹/范界。由于 L_I op≤c0^-1，eval_x Fourier 向量的平方范≤C R³，
    ||n||∞≤R^-2 c0^-2 C R³=O(R),
    ||n||₁=R^-2 Σ||Z_k||₂²≤R^-2 |O|/c0²=O(1).
没有假定逆的 spatial Lp boundedness（锐球情况下尤其不能如此假定）。故 ||n||₄²≤||n||∞^(3/2)||n||₁^(1/2)≤C R^(3/2)。

投影到真实高坐标梯度（L² 收缩）并用空间 Hölder：
    ||D_H F||₂² ≤ 4α² ||T||op² ∫ψ² n²
       ≤ C ||T||op² R^(3/2)||ψ||₄².

## 2. 真条件方差

实际强凸条件 BL 直接给
    **Var_H(F) ≤ C ||T||op² R^(-3/2) E_H ||ψ||₄².**
因此完整 broad-dressed Hessian inverse 的 normalized boundary covariance estimator 围绕其真实条件均值的标准差 O(R^-3/4)。对两个相对掩码 I,I'（均保留合法外壳测试）的迹差同样由条件二范三角得到此尺度，不必分别展开所有 high transfer paths。低可测权 Q 可直接保留为 E|Q| E_H ||ψ||₄²，无须假定 Q 与高场独立。若用 actual conditioned mean Hessian（低场确定）则没有这项随机波动，但其值与真实 Witten covariance 的差仍须按原论证控制。

这不是 Agent3 6306f2e 相对移动反例的矛盾：该例是一个固定有界场上的由条件均值产生的非零反馈，方差估计不约束其条件期望趋零。这里仅覆盖 positive safe 的完整 inverse/Schur covariance 迹；不能自动推广到裸 Schur stiffness 或带未定价 H 外侧乘子的 dressed return，更不能把它等同真正全场 Witten covariance。可将它用于相对移动 covariance 直接平均，保留实际条件均值做 signed orbit ledger。

真实固定驱动 active conditional law 的 BL 常数还未证明；实际低条件场的均值权、相对边界反应以及 critical scaling 仍待证。因此 Gate D 未通过。无新实验或确认集。
