# 实际传播的中性不同源：时间预测面积与可控 Dirichlet 项

上次 a5ad04b 限制在原单帧有界相机函数，传播后的梯度未必有统一 L∞。本次处理真实正反传播、乃至整部电影的任意有界左右联合测试，完全不要求 v 或传播梯度的全空间逐点界。剩余难项是**时间方向的预测面积**，而非空间梯度或简单后验均值。

## 1. 真实两侧半群的不同源 loop 精确分拆

真实驻态 L_+=−H+A，L_- =−H−A，H 的 carré form 为 D∇。一个相机 gap (t_i,t_(i+1)) 内任取两侧有界单态预测
  f_t=P^†_(t−t_i) f_i, g_t=P_(t_(i+1)−t) g_(i+1).
实际 ∂_t f=−Hf−Af, ∂_t g=Hg−Ag。因此反对称 loop
  f Ag−g Af
  = H(fg)+2D∇f·∇g + g ∂_t f−f ∂_t g.
而对称和仍是 A(fg)=fHg−gHf−∂_t(fg)。
这是**真实非对称半群**上的精确局部形式，未替换为 reversible OU 或逼近 gradient。最后差 g∂_t f−f∂_t g 是两侧预测随时间的有向面积，不是同一个乘积的导数。

令第三个测试 U_t=E[W(Y)|X_t]，任意有界全电影 W，或 smooth 时间谱高通 U_t^λ=(I−e^{-H/λ})U_t。后者 ||U^λ||∞≤2||W||∞，Dirichlet E_Uλ≤E_U。上述前两项配对可完全由 Dirichlet form 支付：
  |∫⟨U,H(fg)⟩dt| ≤ (∫E_U)^1/2 (∫E_fg)^1/2,
  ∫E_fg ≤2||g||∞²∫E_f+2||f||∞²∫E_g,
  |2D∫ Eρ[U∇f·∇g]dt|≤2||U||∞ sqrt(∫E_f ∫E_g).
半群真实能量耗散 ∫_gap E_f≤.5||f_i||²、∫_gap E_g≤.5||g_(i+1)||²，无需传播后的逐点梯度界。若 f_i,g_(i+1) 为有界实际左右观测预测且幅度统一，整部电影 Fisher 熵耗散使 ∫_0^T E_U≤O(n)。将所有 n−1 个 gap 配对平均得上述两项总共 O(1/h)，固定 h~b^z。支付一个额外 λ^-1、λ~b^-β 后，为 O(b^{β−z})，只要 β<z 就衰减。这个 bound 不区分源总动量，对不同源中性环流同样成立。

## 2. 整部电影任意联合 W 的非可分离版

对真实插值 L_a（同一 ρ，上一 Fisher–Hodge 推导）或直接 a=1，gap 内 q_L(l|x,t),q_R(r|x,t) 左右**条件独立**，分别沿对应正、反半群演化。固定任意有界联合 W(l,r)，M=||W||∞。定义
  F_t(x)=E[W(Y)|X_t=x],
  J_t(x)=∫ W(q_L A q_R−q_R A q_L) dl dr,
  T_t(x)=∫ W(q_R ∂_t q_L−q_L ∂_t q_R) dl dr,
  K_t(x)=∫ W ∇q_L·∇q_R dl dr.
其中 A 是该实际插值的反对称部分 aA（若要关于 a 求导之 A，最后乘 a 的关系必须保留；a=0 用连续极限，不能除零）。同样乘积法则给完全精确
  J_t = H F_t + 2D K_t+T_t.
J_t 是之前隐藏 score 预测转置差的物理 current contraction：q_L A q_R−q_R A q_L=q_L q_R v·(s_R−s_L)（a 插值时 v→a v）。T_t 则为真实左右 log likelihood 预测时间导数之差的条件平均，所有隐藏非线性与随机记录保留。

给定 x，左右 score 独立、可直接得到
  |K_t|=|E[W s_L·s_R|x]|≤M sqrt(Tr I_L Tr I_R).
上一全电影 Fisher 熵耗散 ∫ E_F≤2M²Σ_j C_j；
左右各 D∫E Tr I_L/R≤Σ_j C_j（跨 gap chain rule telescope），C_j 为真实白化 Gaussian 每帧信息容量。故对任意另一有界整部电影测试 U(Y)、U_t=E[U|X_t]，或 bounded smooth 时间高通 U_t^λ，
  |(1/T)∫⟨U_t,H F_t⟩dt|≤2||U||∞ M ΣC_j/T,
  |(1/T)∫ Eρ U_t 2D K_t dt|≤2||U||∞ M ΣC_j/T
（高通时第二项乘至多2，第一式 Dirichlet 非增）。
两项严格 O(1/h)；不需要 W(l,r) 展成可分离的 low-rank 阵列，也不需要实际隐藏 v 的高阶矩。对于物理 mean ∫ρ J_t，H F_t 项更是精确零。

## 3. 真实剩余时间面积的性质与限制

T_t 精确为
  E[W(Y)(∂_t log q_L−∂_t log q_R)|X_t=x].
若另一协作方的两个负交叉可以严格表示成这些左右预测，则物理 Dirichlet 部分在所有 β<z 中间时间带（支付一个逆 λ 后）已获得衰减，唯一仍需处理的是 T_t 的 signed pairing，不能再把整个 loop 的 L² 最坏范数塞进估计。T_t 在 t 内不是普通同一个乘积导数；只对特殊对称结构或已经证明的条件动态 modulus 可取消。可用前次实际 forward/reverse transpose commutator 把某些边界移除，但要核对具体源及权重。

当 W=1，J_t=0（q_L/q_R 均归一并各 score 均值零）。对于有符号非平凡 W，T_t 并不自动零。实验检测相对临界时间要求的不只是每物理时间 O(1/h)，还需要相对于该普通速率的额外正幂；这里仍未获得全部 T_t 控制与临界低频，故 Gate D 未通过。纯数学推导，无新增真实轨迹。
