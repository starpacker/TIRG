# Laplace 时间滤波的对称有效端点回归及严格负对照

上一提交 fe18f12a 给出任意真实内部子区间的 12 维积分漂移 posterior Fisher-weighted transpose bound。以下把该数学恒等式推广至冻结长 gap 内的**确定性 Laplace 时间滤波**，并证明为何该回归指标单独仍不能成为时间箭头消失的证据。

## 1. 有效端点：把确定性时间导数剩余显式放入回归基底

同一真实驻态、实际白化线性 f(X_t)∈R^m,m=6。固定确定性实 BV 权 h(t)（避免符号与帧距混淆，区间 [a,b]），令
  J_h=∫_a^b h'(t) f(X_t)dt,
  E_L=h(a) f_a + .5 J_h, E_R=h(b) f_b − .5 J_h,
  Z_eff=(E_L,E_R).
分部及真实正/反 Itô，积分漂移 B_±(h) =∫ h L_± f dt 满足
  B_+=E_R−E_L−M_+(h),  B_-=E_L−E_R−M_-(h).
于是 B=(B_-,B_+)=L0 Z_eff−M，L0=[[I,−I],[-I,I]] 对称，与上一真实 12 维回归形式相同。这里是**新增的数学回归变量**（隐藏有效端点），不是新实验读头，也不把 J_h 宣称为已知相机信号。

对整部真实电影 Y 的 Σ_eff=Cov(Z_eff|Y)，R_eff=Cov(B,Z_eff|Y)Σ_eff^+，精确
  Σ_eff^1/2 (R_eff−R_eff^T) Σ_eff^1/2
    =−Σ_eff^1/2 Cov(M,Z_eff|Y)Σ_eff^{+1/2}+transpose.
因此
  E||weighted skew||_HS ≤2 sqrt(E||Z_eff−EZ_eff||² E||M||²).
M± 各自二次矩为 2D tr(Cwh Cwh^T)∫ |h|²dt。
对固定白化信号二阶矩，Minkowski
  ||Z_eff−EZ_eff||_L² ≤ C (|h(a)|+|h(b)|+TV(h)) sup_s ||f_s−E f_s||_L².
只用已有真实 match SNR，无需白化四阶矩。取原长 gap 内 Laplace 权 h(t)=exp(−λ(t−a))，或 real/imag of exp(−(λ+iω)(t−a)), |ω|≤Cλ。TV 与端点幅度一致有界，∫|h|²≤1/(2λ)，因此物理真实三维
  E||weighted skew||_HS =O(sqrt(D||Cwh||²/λ)) = O(b^-1+β/2)
for λ~b^-β, β<2，**统一于原冻结记录的长 gap 长度**。复频率可用实虚坐标堆叠、符号分部逐项，固定有限维常数不改变幂。

重要：有效端点 Σ_eff 一般不是实际 detector density Hessian 的12块，因为包含隐藏 J_h。若实际判据使用原相机端点 Z=(f_a,f_b)，不能将原12维 Fisher 无条件换成 Σ_eff；J_h 对 Z 的回归与条件残差仍需处理（就是前文时间预测面积的另一表示）。本结果是可用于真实时间滤波的加权 covariance 界，不给未加权 R_eff 在 posterior 小特征值上的 uniform bound。

## 2. 决定性负对照：即使该回归 skew 为零，真实箭头仍可强烈存在

不能因为上一类积分漂移 regression 对称而宣布 physical irreversibility 消失。考虑合成 stationary rotating OU（不是 TIRG）：
  dX=(-D I+ωJ)X dt+sqrt(2D)dW, J(x,y)=(-y,x), stationary covariance I.
两端实际观测加独立 Gaussian 噪声 σ² I，间隔 h；令 s=1+σ²,r=exp(-Dh),θ=ωh。真实正反两帧 covariance 的 cross blocks 为 r R_θ^T 与 r R_θ。两 Gaussian det 相同，严格
  KL(P_forward||P_reverse)=4 r² sin² θ/(s²−r²).
而 §1 的端点回归 skew bound 在 D→0 时 O(sqrt D)，趋于0。同一时刻取固定 h,ω 及非零 detector noise, sin θ≠0，真实两帧 KL 却趋向严格正值 4 sin²θ/((1+σ²)²−1)。σ=.2, ω=.7, h=1 时 D=.1,.01,.001,.00001，KL 约 5.1704,16.0471,19.8180,20.3386。见附录 JSON exact formula。

原因不是数学矛盾：积分漂移对**自己的端点/有效端点**天然带对称 Laplacian，真正 time arrow 仍可由位置与增量的相对旋转或条件面积携带。该例违反实际 TIRG 的空间反射约束，所以不证明 TIRG 不会慢化；但严格证明此 regression proxy 单独不能作为 KL 或 θ 的充分证据。必须和真实相机低阶/非线性方向选择、时间预测面积及完整 signed spectrum 合用。尤其实际 H 的低 Dirichlet 频率与非对称 L 的旋转频率不能混为一谈。

无新增物理轨迹，未使用负对照代替真实模型，Gate D 未通过。
