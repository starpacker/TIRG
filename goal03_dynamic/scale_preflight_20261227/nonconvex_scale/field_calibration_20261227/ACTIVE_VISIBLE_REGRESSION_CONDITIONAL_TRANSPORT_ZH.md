# 真实 visible regression 的隐藏条件运输表示：从 odd residual 到可见 tangent Fisher

直接对应协作方 theory/visible.md 式(5),(7),(8) 和本分支 5d1df37 的 balanced-sign gauge。以下将真正的低漂移预测回归残差写成**一个隐藏条件运输方程的解 + 真实 full-state arm tangent score**，不是以积分漂移端点 proxy 替代原判据。可将高隐模和低隐 composite 逐项分开；不假设 actual active hidden law 的 Poincare gap 已知。

## 1. 精确 transport-to-score 恒等式

沿用协作方宏观 d_x=√τ D_x，给定 visible x 的真实隐藏条件密度 k(z|x)。为避免单位混淆，隐藏梯度也用 d_z=√τ D_z，其 k 加权伴随 δ_k，δ_kη=−√τ k^-1 div_z(kη)。真实中心隐藏 drift（工程/宏观单位）b_{−ε}−bar b_{−ε}=t−ε V，t=d_x log k，V=v_x−j。对于任意低方向 a∈R^6、回归候选 m∈R^6（即矩阵 M 的一行），定义条件中心源
  R_{ε,a,m}(x,z)=a·(b_{−ε}−bar b_{−ε})−m·t
                =(a−m)·t−ε a·V .
固定 x 时 E_k R=0。若能构造真实隐藏运输向量 η 满足 δ_k η=R（弱意义；条件数不假设好），实际 arm conditional density bar f_ε(y|x)=∫k f_ε。求导和隐藏分部给
  a·c_{f,ε}−m·s_{f,ε}
    = E[ R−m·d_x log f_ε |x,y,ε]
    = E[ η·d_z log f_ε−m·d_x log f_ε |x,y,ε]
    = E[ h_{ε,a,m}· d log f_ε |x,y,ε],
      h_{ε,a,m}=(-m,η).
这里 R 除以 k 的隐藏分部积分精确支付原 hidden drift center；f_ε 为协作方从**当前完整切口状态**按 L_ε 向外传播的 arm likelihood，未把可见轨道假作 Markov。η 只依 x,z 和真实 ρ，不依赖同一 arm 随机 y。真实 regression error 因而可以用 full-state future likelihood 的实际 directional Fisher 付价。

特别 symmetric exact gauge M=I 即 m=a:
  R=−ε a·V,quad η_ε=−ε η_a,quad δ_k η_a=a·V.
所以 after gauge
  a·(a_{f,ε}−s_{f,ε})=−ε a·j+E[(-a,−ε η_a)·d log f_ε|x,y,ε].
此式与前次 balanced odd residual 完全相容。两符号 full-state tangent 的可见起始位移相同，隐藏运输位移符号相反；可逆点 V=j=0、传播 L± 相同，odd 差严格消失。不把一个大但对称的 t 回归误差单独支付为不可逆增长。

## 2. 真实条件 Poisson / 定义域与高低隐模分拆

固定 x，设 H_z=δ_k d_z 非负 selfadjoint（实际 k，不是被动 Gibbs）。若 R 在真实零均值 H_z^-1/2 定义域，最小 k L² norm 的运输为 η=d_z H_z^+ R，
  E_k||η||²= ⟨R,H_z^+ R⟩_k。
可以保留任何真实条件 gap 的成本；若实际条件 gap≥λ(x)>0，才得到 ≤E_k R²/λ(x)。不能使用前文 passive high conditional λ 代替实际主动 k。

无 gap 时取正则化 H_z+ε0:
  η_ε0=d_z(H_z+ε0)^-1 R,
  δ_k η_ε0=R−r_ε0, r_ε0=ε0(H_z+ε0)^-1 R.
故 regression 右边额外 **+E[r_ε0|x,y]**，其 conditional arm L² ≤E_k r_ε0²。η 能量≤||R||²/(4 ε0)，但这不是 uniform smallness，必须通过 actual low spectrum 或 conditional projected residual 定价。

还可以将隐藏态分成 z=(z_L,z_H)：z_L 包含所有剩余低物理模式与必要的慢复合，z_H 固定高物理 cutoff。分解 R=E[R|x,z_L]+R_H。只在 actual k(z_H|x,z_L) 解 δ_(k_H)η_H=R_H。这时 h_hidden 只改变高隐藏坐标，直接相机读出没有投影；R_low 仍显式留存，不能删除。该路径允许真正高隐藏条件 transport 与前次 camera-aware high→low tangent control 拼接，而不会因高隐藏模式多就粗乘体积。

## 3. 定量 regression residual 的真实 Fisher 上界

令 I_ε^(full)(x,z)=E_ε[(d log f_ε)(d log f_ε)^T|x,z]（协作方实际完整 hidden initial-state arm 的 Fisher），由条件 Jensen，
  E_{bar f_ε}|a·c−m·s|²
      ≤E_k[h^T I_ε^(full) h]
（正则化时加 Minkowski norm of r_ε0）。这给 Eq8 的真实 c−M s 回归剩余一个可检查上界。若采用相同 M on two arms 且另一侧 transpose，可直接按原 Eq7 保持 signed pairing；M 必须按真实矩阵选，不能分别消去两个不相容的 response。对称 gauge m=a 时两边天然同一 M。

I_full 的具体定价可以用本分支真实 tangent-control representation（87200dc；单位转换保留 √τ）。已知 x,z 的 initial tangent h 允许选 camera-aware adapted control，hidden high h_H 的影响只通过实际 hidden→visible Jacobian传播、没有直接测量成本；可将两 sign 对称 transport h_± 的差映入 odd predictor 控制。若运输低谱 residual 小且实际 tangent transfer 衰减，才可得到真正 Eq13/14 的所需中间带负幂。

此处没有假装条件逆谱 gap 已解决，也没有只用高总动量屏蔽处理零总动量 R。它明确提出需要验证的三个 actual objects：centered current residual a·V in hidden conditional, conditional H_z 的低逆谱及高分块 transport, 双符号 full-state tangent transfer。无需重新定义观测或新增物理记录。Gate D 仍未通过。
