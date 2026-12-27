# 原六维 current 方差的静态漂移证据：零时曲率无需新短 lag 拍摄

衔接 d070d446 的四尺度既有静态 ACF 复算。此前正 first-grid curvature 不足以证明真实 C_f''(0)，短时差分需要很高采样精度。本次发现更直接的 **actual stationary drift 一时刻矩恒等式**，可以在独立静态开发协议中检验，不需要 time-arrow movie 或亚帧方向统计。本报告为分析及 prospective 诊断，尚无新物理数据。

## 1. 真正的零时间曲率等式

取真实物理线性单位 Fourier coordinate x_i，冻结白化 f_i=x_i/σ_i（中心化）。实际 L=-H+A，b_i=Lx_i，v_i=Ax_i。平稳 C_f(t)=Re⟨f,P_t f⟩。在实际 polynomial generator 定义域：
  C_f''(0)=⟨L†f,Lf⟩=||H f||²−||A f||²
          =(D² I_i−E v_i²)/σ_i²,
I_i 为真实物理 stationary score 的单方向 Fisher。

亦可直接由 stationarity 对 f Lf 作 product rule:
  0=E L(f Lf)=E (Lf)²+E[f L² f]+2D E∇f·∇(Lf).
所以
  **C_f''(0)=−E b_i²/σ_i²−(2D/σ_i²)E ∂_i b_i
             =[2D(K_i+r+u M2/2)−E b_i²]/σ_i².**
其中 M2=E||φ||²，真实 translation symmetry 使 active Jacobian 期望为零，quartic 部分精确为 −u M2/2，外场 uniform 不进入 Db。没有估计真实 score、没有求真实时间二阶差分、没有连续路径中强迫修改物理。只需要一次真实驻态快照的 b_i（实际模拟器已知 deterministic drift）、M2 和冻结参数。

更稳健地由已证 directional Malliavin D I_i≤C：
  E v_i²/σ_i² ≤ E b_i²/σ_i² + C D/σ_i²
                                  −2D(K_i+r+uM2/2)/σ_i².
实际 r,K,u,M2 物理固定有界，D/σ_i²=O(b^-2)。所以如果真实静态 **E b_i² = O(D)** 在六个低 coordinate 上一致（或真实零时 curvature 下端 ≥−O(b^-2)），即可得真实 **白化低 current 二阶矩 O(b^-2)**。若 b_i²/D 实际随 b 大幅增长，则不能靠原静态低 order ACF 形状推断 current 小。这是对前文 neutral bounded camera-source loops 的显式改进接口，而非单凭近似 OU 拟合。

例如 bounded camera emission functions f,g=C* w，其 ∇只在原 low subspace；使用白化坐标的 Gaussian Bessel，
  E|f Ag−g Af|² ≤ C M_f²M_g² E||Cwh v||².
若上面实际 low drift criterion 得到认证，前次使用整个 v 的 O(b) source bound 可改为 O(b^-2)，再与 full-movie Fisher 高时间谱配对得到未规范化物理源更强衰减。仍必须保留实际临界时间 rescaling 及 hidden propagated sources，不是直接 θ PASS。

## 2. 预先设计的有限预算静态诊断（尚待授权）

已查看现有 R3/R4/R5/R6 static camera 原始 npz，只保存三个 shell 时序；没有全场 X 快照可以重算真实 quartic / active drift。云环境旧完整 checkpoint 已重置丢失，未将不存在的数据假设为可用。旧 raw 仅能做 d070d446 的 time-symmetric grid diagnostic。

若用户同意，可在已冻结新共轭场开发参数上仅对 R3、R4、R5 开展**独立静态 full-state drift moment 诊断**，保持 R6 静态 holdout 完整，不运行任何方向电影、R6 新验证或参数拟合：
- 仅采集真实驻态 full-state 快照的 aggregate E b_i²、E physical M2，按 frozen real Fourier shell 与对应 camera 方向，chain-level 独立误差。
- 预先固定同一真实 active Strang 步法的 coarse/fine、独立新 roots、稳态 burn 与固定样本预算，不以 curvature / arrow 结果调整参数；同时保留每块哈希和必要完整状态快照。
- 主统计 b_i²/D 与 C_f''(0) 的静态 identity plug-in 下端；不能把有限 burn/time-step/采样的点值当成连续真实 invariant certificate。可先做 R3 小批检验 actual cost 与量纲，再依先冻结预算执行其他尺度；不因结果选择保留。
这是一条比再做大量 KL 五帧或短 lag 数值二阶差分便宜的诊断。本次未获取新物理数据、未开确认集，Gate D 未通过。
