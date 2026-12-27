# 真实 12×12 隐藏漂移回归：后验 Fisher 加权的转置差与边界精确取消

协作方指出 12×12 联合 Fisher 的左右隐藏漂移预测转置差。以下给出针对原六实相机低坐标的**有限区间积分漂移**的可验证模块。与此前频域同态 Q residual identity 不同，此处直接在同一真实正反 stationary path、条件整部相机电影下成立，允许任意中性隐藏协方差。能对中间时间长度得到正幂加权界，不要求动态短时 modulus；但必须严格区分积分漂移与协作方若使用的瞬时漂移。

## 1. 真实正反积分漂移与 12 维端点向量

用真实物理相机线性白化坐标 f(x)=C_wh x∈R^m，m=6；选真实记录任意子区间 [a,b] 长 ℓ（可在冻结帧之间，不增加观测）。设 Z_a=f(X_a), Z_b=f(X_b), Z=(Z_a,Z_b)。真实 L_±=−H±A 互为 stationary adjoint。令
  B_+ =∫_a^b L_+ f(X_t)dt,   B_- =∫_a^b L_- f(X_t)dt,
在真实 forward 路径及其倒放上，Itô 有
  B_+=Z_b−Z_a−M_+,   B_-=Z_a−Z_b−M_-.
两 martingale 分属正反 filtration；不假设独立。对线性白化 f，确定性二次变差给 E||M_±||²=2Dℓ tr(C_wh C_wh^T)。
把流向端点的两个预测按左、右排列：
  B=(B_-,B_+)=L_0 Z−M,
  L_0=[[I,−I],[−I,I]]=L_0^T,
  M=(M_-,M_+).
这是实际有向预测的**对称端点 Laplacian**，与物理 UV 算子 K 无关。B、Z 均为隐藏变量，不称其为已测量的新量。

## 2. 条件回归矩阵的反对称边界取消

给定整部实际电影 Y（也可包含区间之外的帧），设真实后验端点 covariance Σ=Cov(Z|Y)，预测跨 covariance K_B=Cov(B,Z|Y)，martingale residual C_M=Cov(M|Y), E=Cov(M,Z|Y)。精确
  K_B=L_0 Σ−E.
正规条件 linear regression coefficient
  R=K_B Σ^+ = L_0 P_Σ−E Σ^+ (Σ^+ 为 Moore-Penrose inverse).
若 Σ 正定（真实非退化有限时间扩散、观测条件密度正时一般成立；下面不需逆正定），R−R^T 的 L_0 项精确消失。即使 Σ 可能奇异，Fisher-weighted antisym 恒等式仍严格：

  S_Y := Σ^1/2(R−R^T)Σ^1/2
       =−Σ^1/2 E Σ^{+1/2}+Σ^{+1/2} E^T Σ^1/2.

因为 Σ^1/2 P_Σ=Σ^1/2，所以 L_0 的合同两项**完全抵消**，不依赖 posterior 是否 Gaussian 或两个端点协方差是否对易。没有把大但对称的 endpoint term 当成不可逆信号。

条件联合 covariance 块半正定，Schur complement（含奇异时 range 条件）：
  E Σ^+ E^T ≤ C_M,
  ||E Σ^{+1/2}||_HS² ≤ tr C_M.
因此逐电影
  ||S_Y||_HS ≤ 2 sqrt(||Σ||_op tr C_M).
这是对**实际随机 Fisher-weighted matrix**的算符（HS 上包）估计，不限 deterministic 方向。进一步 Cauchy 只需要两个二阶矩：
  E_Y||S_Y||_HS ≤ 2 sqrt(E_Y||Σ||_op · E_Y tr C_M)
                ≤2 sqrt(E||Z−EZ||² · E||M||²).
由 stationarity 和实际物理白化信号二阶矩一致（匹配 SNR），第一个量 O(m)；第二个量 =4Dℓ tr(C_wh C_wh^T)。在 d=3、D~b^-3、σ_phys~b^-1/2 时，D||C_wh||²=O(b^-2)，所以

  E_Y ||S_Y||_HS =O(b^-1 sqrt(ℓ)) = O(b^(-1+β/2)),  ℓ~b^β, β<2.

这对任意内部子区间、任意整部 movie 的条件化成立，**无须新增中间帧**。它覆盖真正的端点积分预测 conditional covariance，包括零总动量的隐藏配对。它不是未加权 R−R^T 的 uniform norm：若 Σ 极小，必须保留实际 Fisher 权。

## 3. 与真实 12×12 观测 Fisher 的接口

当所选区间端点恰是冻结相机的两个真实观测时刻，Y 的对应 12 个白化实坐标 y_ep=Z+G_ep。Gaussian score identity 给
  ∂_(y_ep) E[B|Y] = Cov(B,Z|Y)=K_B,
  Σ=I+∂²_(y_ep,y_ep) log p_Y(Y).
因此 R=K_B Σ^+ 就是左右积分漂移预测在真实后验端点 Fisher 度量下的回归，而不是未经归一的漂移导数矩阵。两边用同一个全电影 p_Y；其余帧自由参与后验。
还可得到二次均方形式：Σ=Cov(G_ep|Y)，E||Σ||²≤E||G_ep||⁴ 有界（固定12维）；M± 各自是确定性 linear Gaussian martingale，E||M||⁴≤C_m (Dℓ||Cwh||²)²，不需 M+、M− 独立。故 E||S_Y||_HS²=O(Dℓ||Cwh||²)，同样的 RMS 正幂。

若区间端点在原冻结帧之间，此时 Σ 是真实隐端点后验 covariance，§2 的 L1 加权界仍成立；但不能用观测 p_Y 的这12个 Hess 元替换它，因没有额外中间传感器。对原实际帧距 ℓ=h~b^z、z≈2，bound 可能只为 O(1)，不直接给 extra θ。

## 4. 频率加权的精确余项

若对区间使用确定性时间权 w(t)，正反 Itô 乘积给
  B_+(w)=w(b)Z_b−w(a)Z_a−∫_a^b w'(t) f(X_t)dt−M_+(w),
  B_-(w)=w(a)Z_a−w(b)Z_b+∫_a^b w'(t) f(X_t)dt−M_-(w).
当 w(a)=w(b)，endpoint matrix=w(a)L_0 仍严格对称，Fisher 加权反对称预测中的 endpoint 仍消失。martingale 能量改为 2D tr(Cwh Cwh^T)∫|w|²。但新出现的隐藏时间积分 ∫w' f 必须另行定价；不能用一个常数权短区间结果直接宣称原长 gap 的所有时间频率均受控。随机历史权仍须证明正反适应性或付交叉项。

## 5. 对协作方实际判据的界线

前次同源 coboundary / 全电影 Fisher 熵耗散与这项实际 12 维条件回归有直接数学衔接。它证明了**不同方向的端点积分漂移回归**在真实 Fisher 度量上的转置差，只剩真实正反 martingale；且对中间长度有正幂。协作方未提供具体 12×12 方程文件，本报告不声称其实际 criterion 正好就是此 R。若其使用瞬时漂移、未加权逆 covariance、传播后的非线性源或整个临界 gap 的频率滤波，则仍需严格桥接，尤其上述 ∫w' f 的时间预测面积。无新增物理轨迹，θ>0、Gate D 均未通过。
