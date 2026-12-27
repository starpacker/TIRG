# 真相机固定 gap：直接有限活动 score 修正、bounded forward residual 与尾部 Duhamel 价格
2026-12-28 上海。保持原校准 R3–R5 真共轭场、全场真实 active drift、真实探测器噪声与固定工程 gap .004。只复算旧已批准的无序静态细步幅样本，无新增物理 acquisition、无确认集访问，原零场 discrete MH 不混用。

## 1. 负结果：平稳 Galerkin 矩阵并非天然更好
先以真正有界低相机径向/闭合多项式 × 原始 detector-smoothed Gaussian envelope 为基，补充与相机低场正交的零模平方、高壳能量的 bounded 乘积；入口是实际条件带噪函数准确分解。真实 L 和全场梯度都解析。训练另一静态根的 Galerkin 使用经验 Gram、反对称部分与严格 Dirichlet 形式，保持训练度量中的耗散。前后两路矩阵由旧静态矩决定，不按箭头符号拟合。然而在真实 held root，平稳矩阵近似对有限样本非常敏感，出现异常大的 residual（R3 两根 B 传播误差约 .0026–.46，比原约 4e−5 大很多，R5 更严重）。冻结负结果，不拿矩阵的训练耗散当实际正确的传播。增加全局高壳 scalar bank 同样没有自动改善。

## 2. 只修正实际 OU 传播残差，而不重建整套生成元
令已有精确有界 noisy OU trial u0(s)，构造 u(s)=u0(s)+k(s)w，k=(1−exp(−αs))/α，α=相机对应参考衰减率，w 是上述 generic bounded basis 的线性组合。真实 forward r(s)=r0+k'w−k Lw。显式逆 surrogate residual 同样为 r0+2j_t∇u0+k'w−k Lw+2k j_t∇w。只在另一根的静态数据上分别最小化真实 forward 与实际显式逆 surrogate 的 time-integrated residual，轻微 penalize 解析梯度 sup；从不拟合方向点值或箭头标签。起点严格相同。使用相同上一轮 score-defect 对实际逆误差定价，保留有界梯度 sup 误差。

|R|前后二阶 bounded correction B 的 held propagation 改进倍数|
|---:|---:|
|3|0.990–1.057|
|4|1.019–1.227|
|5|1.544–2.029|

R5 稳定约 1.54–2.03× 改进，两根全部 6 项；R3 只是近乎持平，R4 小幅改进。更大的高壳 scalar bank 仍不值得采用；不把事后各项最小价冒充冻结 gate。

## 3. 不再以被动弱活动拟合固定实际 score 参考
对真实 active r_d=j_t−δ_ref S_d，b_ref=P−h，j_t=β+h，h 为任意 gradient。之前从数学 passive QMC 冻结 h 与 S；此处真实静态残余可继续优化而不使用箭头时间信息。
固定旧真实 h0、S0 和三个高模 antisym U-gauge 候选，加入显式真实梯度方向 h0、Gaussian cubic gradient、常数零模、全场线性、零模线性、高壳线性。若 h=h0+Σu_i H_i, S=Σv_s S_s，真实 residual 精确
    r = j_old + Σ u_i H_i − Σ v_s (δ_P S_s−S_s h0) + Σ_{s,i} v_s u_i S_s H_i.
因此 Gram 静态二次 objective 的两个参数块分别为普通线性最小二乘。交替 8 次，只在另一根固定 stride12（每根52记录）上最小化 residual squared，不使用任何带时间箭头信息。初始 h、S 完全来自旧 passive QMC 数学拟合。R5 独立 held root ||r||：0.26390→0.14213（1.86×），0.34399→0.16138（2.13×）。仍无真实 stationary population 误差；有明确结构上的进展。需要在较密的旧静态记录上继续复核，不把训练残余当 true score norm。
 
## 4. 新的误差公式：反向 score 不必使用 global gradient sup 全价
对同一 forward trial u(s)（真正初始 detector-conditioned f），e_u(s)=T_s f−u(s)，r_u=∂u−Lu。真实定常 forward contraction 给
    ||e_u(s)||_2 ≤ ∫_0^s ||r_u(a)||_2 da ≡ E2_u(s),
且 sup |e_u|≤2 sup|f_obs|（精确 noisy OU trial 由 Markov contraction，通用修正版要另加其 sup 修正大小）。前后 trial 都使用固定真实 t，不改变观测间隔。双残差精确式可以把 forward error 放在逆 residual 上：
    p−p_hat = −∫_0^t <e_u(t−s), r_v*(s)> ds  （整体符号依残差定义，绝对值不受影响）。
显式逆 residual r_v*=r_ref−2a·∇v，||a||≤||r_d||。
因此对任意 κ≥0，
    ||e_u ∇v||_2² ≤ κ² E2_u² + (2 sup|f_obs|)² Eρ[(|∇v|²−κ²)_+].
直接得到总误差上包
    ∫ [E2_u(t−s)||r_ref(s)|| + 2||r_d|| min_κ sqrt(κ² E2_u² +(2B_f)² E[(|∇v|²−κ²)_+])] ds.
这是实际 gradient tail 的误差，不需要把每条路都按全局 sup gradient 收费；还可与上一轮能量 product 证书取较小值。使用真实 stationary moment 才严格。当前数值是既有旧无序静态 plug-in 和固定 16×16 数学 Gauss-Legendre 积分，未做置信与时间积分严格认证。R5 第一根 B 三 pair 已复算，前轮实际噪声 propagation error .0005766,.0005480,.0007175 降为 .0001705,.0001575,.0002006；约 3.38–3.58×。仍不足以把 R5 actual movie KL 宣布正下界；需第二根、refined score 与 forward correction 联合，并处理总体尾部认证。
 
另一个推广（待数值接入）：因为 j=δρ S_d+r_d−(I+S_d)a，而 stationary <j,∇φ>=0，有 <a,(I−S_d)∇φ>=<r_d,∇φ>，同时 <a,δ_ref T>=0。对任意 W、gradient φ、antisym T，
    <a,W>=<r_d,∇φ>+<a,W−(I−S_d)∇φ−δ_ref T>.
这是精确的实际 score-defect adjoint 修正，后项乘积可由 ||r_d|| 与可计算 vector residual 认证。可以对实际 noisy movie propagated test 用定制梯度/通量消元，而不是单一全局 score sup。所有这一切尚未形成严格 full five-frame KL/scale exponent 证书，Gate D NOT PASS。

## 5. 最终补充
R5 加密 152/根的 fixed-refined-reference held score residual 分别 0.14889,0.15473，联合 bounded correction 后 B 两根的误差范围 .0001755–.0002795（low bank dual）。相较原 .000548–.000774，改进约 2.6–3.6×，未达到 R5 正下界。真实 gradient-tail Duhamel 两根 B 数值（prior→tail）：[[(0.0005765806181940261, 0.00017045583180962478), (0.0005479816407518167, 0.0001575037223713998), (0.0007174501868637, 0.00020060441298581146)], [(0.0006303425209067044, 0.0001827900816163363), (0.0007142082264457873, 0.00020585811574708548), (0.0007736102801654016, 0.00020858005091002385)]]。完整输出因 NumPy bool 序列化故障未写出，两个 B 根的 stdout 数值已原样恢复至 B_log_replay.json，代码修正为原生 bool；A 不宣称已归档。
