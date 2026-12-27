# R3–R5：完整有限谐波图的平稳控制量与全生成元残差证书入口

## 研究边界

仅复用已经授权且完成的六个独立 static-only roots；没有新增动力学轨迹、电影、确认数据或修改原零外场协议。以下估计属于开发诊断，不是 Gate D PASS。原始快照 SHA256 在各 JSON 中给出。

## 1. 对所有反对称矩阵元实施真正零均值的控制量

固定此前的九维电荷 +q1 基底：第一相机坐标、实际闭合伙伴、三个动量带的平方/梯度平方及立方复合。用真实连续生成元 L（不是离散步进漂移）计算
\(Z_{ij}=\operatorname{Re}(\bar f_i Lf_j-\bar f_j Lf_i)/2\)。
真平稳分布下其均值就是 A 的反对称矩阵元。以先前平移不变量的 LF 及
\[ L\operatorname{Re}(\bar f_i f_j)=\operatorname{Re}(\bar f_iLf_j+\bar f_jLf_i)+2\operatorname{Re}(\nabla\bar f_i\cdot\nabla f_j)\]
为控制量，联合拟合所有非对角元，独立根互换训练与测试；归一 Gram 相对特征值截断固定 10^-6。所有统计仍使用有限步长、有限 burn 的既存样本；不能把受控矩阵的恒等反对称性当作平稳性验证。误差使用逐链删除且重新拟合的 jackknife，不是严格置信区间。

细步长，工程 λ=10，完整有限图有效反对称 (F_{01}=U_{01}-(C^*T_a C)_{01})：

| R | A 原始 | A 控制后 (SE) | B 原始 | B 控制后 (SE) |
|---|---:|---:|---:|---:|
| 3 | 0.027327 | 0.0004580 (0.0006937) | -0.003923 | -0.0017852 (0.0005550) |
| 4 | -0.023016 | 0.0000050 (0.0003766) | -0.011884 | -0.0014395 (0.0004143) |
| 5 | 0.031130 | 0.0000543 (0.0002982) | -0.034520 | -0.0019615 (0.0006004) |

B 在三个规模符号一致，A 未分辨；有限图内的反对称反馈仅约 10^-8–10^-6，明显小于 B 的直接项。估计精度改善不证明真实全空间反馈小，且 B 未显示单调的尺度衰减。这里 λ 是工程频率，物理频率为 λ/κ²；不能当作固定物理频率对照。

## 2. 不依赖谱隙的全空间、带电荷的残差上界（解析式）

设 G=λ+H，L=-H+A，H 的 Dirichlet 型为 D E|∇h|²。真平稳的平移作用使 L、H、G 保持每个电荷子空间。对整数波矢 p≠0 的任意复测试函数 h，平移群的生成向量为 (t_a=(i k_a X_k)_k)。令 (\Gamma_{ab}(X)=\operatorname{Re}\langle t_a,t_b\rangle=\sum_k k_a k_b|X_k|^2)。电荷协变性给出 (t_a\cdot\nabla h=i p_a h)，所以在 Γ 正定处
\[ |\nabla h|^2\ge p^T\Gamma^{-1}p\,|h|^2.\]
若退化，可使用 Moore–Penrose 逆并限制到合法轨道方向；本诊断的全部实际快照 Γ 正定。故任意同电荷残差 r 的真负 Sobolev 范数满足
\[ \|r\|_{G^{-1}}^2=\sup_h\{2\operatorname{Re}\langle r,h\rangle-\langle h,Gh\rangle\}
\le E\frac{|r|^2}{\lambda+D p^T\Gamma^{-1}p}.\]
此式直接来自逐点 Cauchy–Schwarz，只要求真实平稳、平移对称和形式定义域；不是对静态条件配分函数或假定谱隙的估计。

令 (R_\lambda=(\lambda-L)^{-1})。反对称 A 不改变能量消散，因此
\[ |\langle f,R_\lambda r\rangle|\le\|f\|_{G^{-1}}\|r\|_{G^{-1}}.\]
任取近似 (u_j\approx\lambda R_\lambda f_j)，实际生成元残差 (r_j=\lambda f_j-(\lambda-L)u_j)。全空间有符号投影误差严格满足
\[
|\lambda(\langle f_1,R_\lambda f_2\rangle-\langle f_2,R_\lambda f_1\rangle)
-(\langle f_1,u_2\rangle-\langle f_2,u_1\rangle)|
\le \|f_1\|_{G^{-1}}\|r_2\|_{G^{-1}}+\|f_2\|_{G^{-1}}\|r_1\|_{G^{-1}}.
\]
取实部亦成立。这个入口只需要真连续 L 以及静态矩，避免未知的反向漂移、隐变量 score 和完整动态谱。但真平稳期望必须有可靠上界。

## 3. 直接测量真实生成元残差：有限图不够

使用独立根白化两目标，拟合完整真实生成元最小残差，固定 rcond=10^-8，另一根评价。拟合目标为上述电荷权重下的残差 L² 量，不是前面的 Galerkin 拟合；两种近似不要混合。细步长 λ=10：

| R | A signed approx / dual error plug-in | B signed approx / dual error plug-in |
|---|---:|---:|
| 3 | 0.01229 / 0.03828 | -0.00289 / 0.03639 |
| 4 | -0.01037 / 0.06329 | -0.00472 / 0.05929 |
| 5 | 0.01339 / 0.08928 | -0.01606 / 0.09297 |

残差上界 plug-in 远大于近似有符号信号，不能证明全空间 B 信号或 A 衰减；电荷权重仅带来小幅改进。所有 λ=1,3,10,30,100 和两步长完整保留。这个失败是有价值的：即使有限图矩阵估计显著改善，仍不能直接用它证明全空间结论。要缩紧误差，需要目标导向的双残差校正或对被截断复合源的真实负 Sobolev 矩建立更强控制，而不是重复提高有限图矩阵统计精度。

对于双残差校正，可令 (v_i\approx R_\lambda^* f_i)，有严格恒等式
\[
\langle f_i,\lambda R_\lambda f_j\rangle
=\langle f_i,u_j\rangle+\langle v_i,r_j\rangle+\langle f_i-(\lambda-L^*)v_i,R_\lambda r_j\rangle.
\]
最后项是两个真实 G^-1 残差范数的乘积。真实 (L^*=L-2v\cdot\nabla) 含未知平稳概率流，先前有限 Hodge 投影仅可近似；不能把近似反向 L 当真生成元。下一步须建立可验证的 Hodge 差额及有界梯度/尾部控制，再使用这一二阶误差。

## 复算

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python static_harmonic_skew_control_variate.py`

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python static_charge_resolvent_residual.py`

无需额外物理调用。数据路径为前述六个已归档的静态快照；代码只读取、不调用采样主入口。
