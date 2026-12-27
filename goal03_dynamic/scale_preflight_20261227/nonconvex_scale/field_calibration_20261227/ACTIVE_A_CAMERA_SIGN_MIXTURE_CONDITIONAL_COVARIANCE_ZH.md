# A 相机固定驱动的全阶 sign-mixture 恒等式：真正中性条件协方差

此前仅证明 A 的直接条件 curl 对 g 符号奇偶有额外选择，及局部中性面积 A 至少四阶、B 三阶允许。本次把该选择推进到**整部实际主动电影的正反 likelihood contrast 全阶恒等式**。它将 A 相机的真正非线性偶响应写成一个驻态端点项与两个隐藏奇变量的条件协方差。没有把固定物理 g 当成弱展开。

## 1. 同一物理尺度下的 ±g 数学配对

对原零场协议取 H=0；对新独立共轭场协议若取数学对照，则 g 与 H **同时变号**，r,u,Λ,D、camera、帧距保持不变。两个协议独立，配对不表示新增仿真或改变冻结实验。令真实漂移 b_±=b0±g F，其中 b0=−∇U 为同一 r,u 的零外场被动漂移，F=P|∇φ|²（共轭场版本另加 H/g e0），g 非零固定物理驱动。用被动驻态路径 P0 作参考；实际 ±g 驻态 path law P_±，其倒放 Q_±，初始密度比 r_±(x)=ρ_±(x)/ρ0(x)>0。

A 的 T=全局场符号反转×沿 x 半盒平移，逐点固定 A 的三个复 camera modes 与共轭；T 把 +g 路径律映成 −g 路径律（外场同变号）。独立 Gaussian 读噪保持。因此 A 整部电影的 forward (p_{+,A}=p_{-,A})，reverse (q_{+,A}=q_{-,A})，对任意固定 g、帧数和尺度精确。B 不具有这个固定 camera Y 的 T。故对 A 可等价使用 latent path 的 sign mix P_m=(P_++P_-)/2 与 Q_m=(Q_++Q_-)/2，不是将 +g 本身的路径偷偷替换为被动。

## 2. 精确 Girsanov 分拆

在有限物理记录 [0,T]，由非退化有限 Galerkin 扩散的 Girsanov（光滑局部有界漂移、保守非爆炸；必要时停止再由两边非爆炸取极限），相对 P0：
  p_±=r_±(X_0) exp(±g(E+O)−g² R),
  O=(1/(2D))∫ F∘dX       （时间倒放奇）
  E=−(1/2)∫ div F dt−(1/(2D))∫ F·b0 dt  （倒放偶）
  R=(1/(4D))∫ ||F||²dt  （倒放偶）。
在本 Fourier active F，div F=0（三阶动量导数要零模梯度，常向量外场散度也零）；保留此项不影响恒等式。因 P0 真实被动可逆，q_±=r_±(X_T) exp(±g(E−O)−g² R)。

定义 ℓ(x)=.5 log(r_+/r_-)，s(x)=.5 log(r_+ r_-)，以及
  a=g E + .5(ℓ(X_0)+ℓ(X_T)),  （时间偶，T 奇）
  b=g O + .5(ℓ(X_0)−ℓ(X_T)),  （时间奇，T 奇）
  c=.5(s(X_0)−s(X_T)),         （时间奇，T 偶）
  d=.5(s(X_0)+s(X_T)).
则 sign mixture 的两个 latent 路径密度恰为
  p_m=exp(d+c−g²R) cosh(a+b),
  q_m=exp(d−c−g²R) cosh(a−b).
这里 T 指刚定义的空间/场变换而非时间倒放。T 奇偶来自 F(Tx)=−T F(x) 以及 r_+(Tx)=r_-(x)。

## 3. A 真正的 likelihood contrast：端点 + 隐藏奇量乘积

令 μ=(P_m+Q_m)/2 为 balanced latent mixture，并记 t_c=tanh c, z=tanh a tanh b。精确双曲恒等式：
  δ_m=(p_m−q_m)/(p_m+q_m) = (t_c+z)/(1+t_c z).
A 的真实观察 δ_A（原 +g 的 forward/reverse contrast）恰是 E_μ[δ_m|Y_A]。在该真实 mixture 中，T 固定整个 Y_A，故
  E_μ[tanh a|Y_A]=E_μ[tanh b|Y_A]=0,
  E_μ[z|Y_A]=Cov_μ(tanh a,tanh b|Y_A).
这个等式将此前“两个隐量可中性合成”的障碍具体化为 A 的奇-even action 与奇-odd work 两个有界隐藏变量的协方差。分别屏蔽条件均值无法使乘积变小。

进一步
  δ_m−t_c = (1−t_c²) z/(1+t_c z),
  |δ_A−E_μ[t_c|Y_A]| ≤ 2 E_μ[|tanh a tanh b||Y_A]
          ≤2 sqrt(E_μ[tanh² a|Y_A] E_μ[tanh² b|Y_A]).
因为 (1−t_c²)/(1+t_c z)≤1+|t_c|≤2。这里保留了额外 even density endpoint 项 t_c，不能直接宣布 A 有二阶系数统一或正指数。低驱动正则展开时可得 δ_A 偶函数，但上式是固定 g 的非微扰恒等式，不依赖该展开。

## 4. 与真实物理 K curl、端点密度的联系

前文实际 active split F=∇Ṽ−K Pφ²（Ṽ 含物理共轭线性势）给
  b=−(g/(2D))∫ K Pφ²∘dX
    + .5[(ℓ−gṼ/D)(X_0)−(ℓ−gṼ/D)(X_T)].
因此奇-odd work 的非端点部分是**同一真实 Laplacian-current gauge 的一形式 circulation**；奇驻态密度修正显式保留。不能用仅物理低 Fourier 外 K 的小量替换整个隐藏工作。这个拆分与前次 neutral Stratonovich 面积及 Fisher–Hodge 配对一致。

另外，对 latent sign mixture 的完整 KL（积分存在时），
  log(p_m/q_m)=2c+log cosh(a+b)−log cosh(a−b).
P_m 本身是两个各自驻态过程的 mixture，首末边缘完全相同，所以 E_{P_m} c=0 **精确**。因此
  I_A=D(P_m^Y||Q_m^Y)≤D(P_m||Q_m)
      =E_{P_m}[log cosh(a+b)−log cosh(a−b)]
      ≤2 E_{P_m} min(|a|,|b|,|ab|).
最后不等式用 log cosh 的 Lipschitz 性、偶性以及 tanh 的 Lipschitz 性（对 b 求导的两 tanh 和 ≤2|a|）。这是合法的完整路径上界但隐藏大量自由度的 a,b 可能很大；不能把它当作紧致的相机临界尺度上界。端点项在 latent KL 期望抵消不代表 camera δ 的端点投影自动点态为零。

## 5. 下一步真实需要的界

A 相机的中性条件协方差现在有可定位的物理对象：tanh a 与 tanh b，外加 even 驻态密度端点。B 允许 T-奇条件均值，因此没有相同消除。要获得固定物理 g 的正指数，仍须在真实电影的左右 Fisher/实际时间谱中统一压制这些有界奇变量（或其协方差及端点），不能用 g_eff 小的形式量减去隐藏 path action 的体积发散。合成标量恒等式 210 组确定性复核见 JSON。没有新增物理轨迹或开放确认集，Gate D 未通过。
