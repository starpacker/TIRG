# 独立静态共轭场与质量校准之后，local gradient 源的实际动态 response

继承 true active finite-u translation identity；本文件是数学上对已经定义的静态 calibration family 的切向分析，**不选择/改动任何 H,r、ξ target、确认或原 H=0 规则**。原与独立校准分支分开。

在原 λ=J 物理源方向，添加数学探针 +εPφ²，真实相机任意非零模 movie functional F 满足

    F_ε=−(2r/u) F_H.

但 true zero mean statistic M=E X0 不是同一坐标不变量：M_ε=−(2r/u)M_H+2/u。对于第二个静态匹配量 C（例如用 centered structure factor 定义的 ξ/L，必须逐定义检查 translation invariance），若 C 只依赖 translation-invariant 静态 law，则 C_ε=−(2r/u)C_H。若 C 用 raw 未中心化 zero-mode power，则应先核对 M=0 下的导数或使用相应 correction，不得直接套用。

令已独立 calibrate 的静态 susceptibility Jacobian

    A = [[M_H, M_r],
         [C_H, C_r]].

它必须是真正静态一阶 derivatives（可独立 field/mass probe），不是正的 Dirichlet response Gram。只有 A nonsingular 且静态校准族局部可微，隐函数定理允许固定目标 M=M*, C=C*，对 ε 的 compensating physical derivatives 为

    (H′, r′)^T = (2r/u,0)^T − (2/u) A^-1 (1,0)^T.

对任何真实 fixed h movie statistic F 沿这条数学静态校准族的切向为

    dF_cal/dε = F_ε+F_H H′+F_r r′
              = −(2/u) (F_H,F_r) A^-1 (1,0)^T
              = −(2/u) (F_H C_r−F_r C_H)/det A.

**显式 r/u 坐标 shift 项严格取消，但真实 field/mass 动态响应与静态 calibrator 焦散仍在。** 因此「把局部 gradient 方向吸收到场」与「在实际保持两个物理静态目标的 family 中 arrow contribution 为零」并不是一回事。若 A 条件数变差，field/mass 的 dynamic overlap 可被放大；若 numerator 真正为零，则该校准 family 的 local generated direction 才一阶不可见。该结论也支持保留 field/mass calibration evidence 与 fixed h movie evidence 分开。

在原实际 camera-only Fisher block H 与 ε rank≤1；加入实际零模 M 及独立 C 后，辨识需要 A 和 dynamic gradient。对于原未校准 H=0 的 response 仍用原 Ward，不混入上述 calibrated path。若 λ≠J 独立 vertex probe，需再保留 kinetic coefficient a 的 translation response；本式只限 λ=J。

这个 result 对 finite R、u>0、任意真实被动/主动、固定非零模 h 均为 exact algebra/IFT，不是 Gaussian 扰动。已有 independent R3 512 frozen pilot 不含 ±field/mass movie derivative，不能识别 numerator；旧 static Gram 也不提供 det A 的置信界。需要用已授权静态观测、真实 Poisson/response bounds 或独立获批的协议来定价，而不能因希望 IA<IB 选择参数。本文件不申请也不消费新增预算，不打开 confirmation。临界族 Jp 仍需证明，Gate D 未通过。
