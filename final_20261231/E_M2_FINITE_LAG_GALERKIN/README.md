# E 数值补充：真实两格点非高斯 M2 的有限物理时滞见证双路生成元复算

接 E_M2_STATIC_FISHER_REPLAY 的同一**示例** interacting 两格点四次 Hamiltonian 和 reader。此次不重复静态 Fisher 恒等式，而用真正非平衡 generator 的 finite polynomial Galerkin matrix exponential 独立核验有限 h 的跨时反对称 witness。**没有物理模拟轨迹、没有新增物理样本、不是原 Phase04 正式确认。** 这是确定性矩阵代数在冻结示例上检查理论预测。

取 measured U=a_x,V=a_y，真正原 M2 L=(-Γ∇H+gK∇H)·∂+ΓT_b Δ。基底包含四坐标奇总次数≤d 的全部 monomial，d=1,3,5,7，维数 4、24、80、200。利用真实 Gibbs Gram G，独立建立：
(1) Gibbs IBP 双线性式
    <f,Lg> = −T_b E[(∇f)^T(Γ I + gK)∇g];
(2) 直接把原 polynomial drift 和 diffusion 作用到每个 monomial，扩展 polynomial 并以原 Gibbs moments 逐项形成 matrix。
(1) 保证 symmetric negative / anti-symmetric decomposition；(2) 无需用这个恒等式计算。两者矩阵相对误差所有组合 <9×10⁻¹⁶。采用 Cholesky whitening，求有限压缩生成元 exp(h L_d)，在真实 stationary Gram 计算 F_d(h)=<U,P_hV>−<V,P_hU>。无 OU substitution，不把 d=1 线性压缩当完整模型。

两种静态求矩网格 .1 与 .05，全部 8 个 generator checks、每种 5 个 h=.001,.005,.01,.02,.03；40/40 数值点在真正 analytic bound 2gT_b h±M h² 内。例 h=.01：

| 最高次数 | 维数 | F_d(.01) fine |
|---:|---:|---:|
| 1 | 4 | .003890356471453754 |
| 3 | 24 | .003882670946352689 |
| 5 | 80 | .003882670142559367 |
| 7 | 200 | .003882670142439127 |

从 d=5 到 d=7 变化 1.21×10⁻¹³；粗细积分结果一致到所示精度。Hessian moment 数值给 M≈3.106507622；理论上下界在 h=.01 分别 .003689349237784407,.004310650762215593。真实理论 window h≤gT_b/M≈.064380978（以上静态矩值为 quadrature 近似；另有保守的强凸 Gibbs 上界：E U²≤T_b/r=1 ⇒ H_UU≤r+κ+4uT_b/r=5.5，M≤5.72，h≤.03496503 即严保证，故全部五个测试时滞都是实际理论允许窗）。

反射 even 控制无需矩阵近似才能得零，它的真实全部正逆电影因 symmetry 严格相同。allowed 的这个非零跨时 witness 与前次预测 I~λ² 和显式样本复杂度上下界吻合。有限 Galerkin 逐级收敛为数值佐证，未为无限 polynomial closure 给定残差认证或声明计算了真正 full movie KL 的 finite-h 值；确切非零仍来自 E 的解析 witness bound。符号、归一化及空间交互都由两条生成元途径重复检查。

`OPENBLAS_NUM_THREADS=1 python lag_replay.py` 复算（NumPy, SciPy）。旧 Phase01 报告的 16 项 exact/dynamic calibration 另计，原包在本轮未能直接读取。当前**独立 E 理论及示例数学数值佐证完成**，正式 Phase04 仍因 D 未通过而不启动，不能作为原冻结临界参数的确认试验。