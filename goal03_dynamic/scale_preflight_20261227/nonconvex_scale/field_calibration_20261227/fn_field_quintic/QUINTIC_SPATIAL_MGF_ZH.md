# B 冻结单边 MH：线性高斯参考的 Wick 三次 remainder 严格 L2 上界

仅针对参考 proposal y_l=(1-hQ)x+sqrt(2h)Z，以及相同线性参考 W_l；真实 mean shift 和 W_t−W_l 必须另扣预算，不能据此宣称原门 PASS。

令 x~N((K+1.8)^−1)，eta~N(2h I)，M=(1-hQ)x，v=2h*123，v_y=Var[y_l(r)]。A=Pi(F y_l²)，B3=Pi(:y_l³:_{v_y})，F 是实际公开数学定义的 force field，不改物理模型。将 eta 条件 chaos 分解成 A_j,B_j；向量 Mehler+Jensen+Nelson 2→4 给
E_eta |<A,B3>|² ≤ (Σ3^j||A_j||²)(Σ3^j||B_j||²).
对每个范数用 Pi 的 L2 contraction，保留两个空间平均（不能再用点空间 Jensen，诊断显示会使 L2 到9.86e−5）。设 d=v−v_y，则两因子分别上界于
avg_r F(r)² [M(r)^4+14 v M(r)²+19v²],
avg_s [(M(s)^3+3d M(s))²+27 v (M(s)^2+d)²+162 v² M(s)²+162v³].
对独立 proposal1 平均后的 W_l² 加权，计算上述乘积的精确总体高斯积分上界；不做 QMC 作为证书。

原 W_l 168 个有理单项乘积，W_l² Wick 化并积分独立 proposal1 后仅 406 个非零源 Wick 单项，次数 0/2/4/6 分别 1/21/84/300。原始 Fourier 模态的 QF quadratic form B_{ij}=−9 (k_i·k_j)/50（仅和频合法）；F(r=0)=xᵀ B x。Gaussian F tilt λ 的协方差 C(λ)=C0+λC1+λ² C2，C1=2 C0 B C0，C2=4 C0 B C0 B C0，各项全部 Fraction exact。对 L=t M(0)+u M(lag) 的线性 tilt，均值 m=C(λ)l；原 C0 Wick 单项在 tilted measure 下用 covariance change ΔC 重新配对，ΔC 从 λ 起，因此最多 2 对。依次 λ0/1/2 的 exact contraction polynomial 406/2578/4252 terms。MGF:
E W² exp(λF+L)=det(I−2λC0B)^−1/2 exp(lᵀC(λ)l/2) E_{m,C(λ)} W²。
仅需要 λ² 型（乘2获得 F²）。把 base bivariate Gaussian moment 用 Isserlis 递推，再结合 t,u 组合导数。空间 translation 令 F 定点 r=0；W 的各 term 总波矢=0，全部 48 signed permutation 对 W coefficients 和 B 整数矩阵 invariant 已精确验证。2197 个 lag 精确按 84 个 orbit 合并，multiplicity 总和2197，无截断。

相位用 mpmath.iv 45 位有向区间后向外转 binary64；复杂数 ball 的半径用真实/虚部绝对值和作为乘法上界，每次加乘含 1e−13 局部 guard（远大于 IEEE binary64 基本运算误差），另绝对 1e−290 防止次正规/下溢遗漏；最终端点 nextafter 向外。Fraction 到 IEEE 转换误差直接 Fraction 比较计入半径，不靠假定十进制一致。独立 exact rational 零 lag 一元 MGF 检查通过，期望7.1074080254009715 被 ball 包住，另 W² 常数项等于独立 Wick 正交范数。此处没有浮点 BLAS reduction、没有数值积分误差、没有抽样尾漏。物理公式未改。

**所得 E W_l² (h/24)² Mehler majorant 区间 [4.411420107607167e−10,4.41142010800456e−10]；因此 L2 ≤ 2.100338093737425e−5。** 此区间是 nonnegative majorant 的总体积分，非实际残差的下界。仅为线性参考 main 之外的 Wick B3 remainder；W_t−W_l 与 y_t−y_l 仍为独立未决项，无完整实际 one-edge proof 或 Gate D 结论。
