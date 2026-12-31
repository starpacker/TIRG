# R136 — 真红外谱和响应的联合排除：固定小负质量窗内不存在非平凡长尺度两点极限

18:33 检查协作独立分支 commit [65f10a893178e6d27cac51ca668f83c9057c52d4](https://github.com/starpacker/TIRG/commit/65f10a893178e6d27cac51ca668f83c9057c52d4)，其 moving_static/IR_ZH.md 首次补上 R131 尚缺的实际尖球投影红外连续性。只引用、不合并独立分支。主线复核关键代数，并直接推出真实非平衡线性响应在波数/频率上的联合连续。无新增物理积分。

## 1. 红外结构因子与真正时间相关

协作证明在先前 LS 真正固定窗内，定义 S_R(k)=V Var(f_k)，C_R(k,t)=V E[(P_t f_k−Ef_k) overline(f_k−Ef_k)]，其中 f_k 为真实 Fourier 模态。其 Hessian 四迹控制与尖球移位薄壳处理给
    c≤S_R(k)≤C,
    E||∂P_t f_{k'}−M_q∂P_t f_k||²≤C exp(Ct)|q|^(1/4),
    |C_R(k,t)|≤C exp(−ct),
    sup_t |C_R(k',t)/S_R(k')−C_R(k,t)/S_R(k)|≤C|q|^α.
其中 |k|,|k'|≤1/2，q=k'−k，M_q 为乘频率相位的单位变换，常数独立于体积。

独立核查关键代数：
* 对对称 A 和 Q，tr(A+εQ)^4 的 ε² 系数为 4tr A²Q²+2tr AQAQ，二阶导为 4(2tr A²Q²+tr AQAQ)，且 |tr AQAQ|≤tr A²Q²；故原扩散 Hessian 四迹的负项确实支付 ≥4 B。
* 原共同度量 J+J^T≤2βI 给 4tr A³(J^T A+A J)=4tr A⁴(J+J^T)≤8β tr A⁴。
* 原球投影 P 非交换，令 v=P M_q u、z=(I−P)M_q u，则 (∂_t−L−Db^T)v=P[M_q,L_X]u+P L_X z−P M_q(I−P)L_Xu；最后两项都是必要的，未使用尖球 L⁴ 乘子一致界。壳模数 m≤CVr 与 Hessian 四迹给 O(r^(1/2)) 的平方误差，接着配对损失 r^(1/4)，对梯度范取根号给 r^(1/8)。时间积分在 T~log(1/r) 截断得到 Hölder。
* 对实际非可逆半群，两次共同 P_s 演化 covariance 的极化恒等式仍精确成立，耗散项为 −2D E<∂P_s f, ∂P_s P_t f>；这并不错误要求 P_s self-adjoint。有限窗尾由统一 Poincaré 衰减支付。

此协作结果不把静态谱上界当连续性，而直接处理真实尖球 UV 边缘。对任意 diverging L_R，sup_{|k|≤b/L_R}|S_R(k)/S_R(0)−1|→0；任意发散时间尺度上的真实 normalized connected autocovariance→0。特别冻结 L/ξ 的二阶矩长度有限比路径失败：ξ_R/R≤C R^(−α/2)→0。不能推出所有定义的 ξ_R 绝对有界，也不外推到深负质量。

## 2. 独立补充：真正共轭响应在联合 k,ω→0 下也平坦

记 u_t^k=∂P_t f_k，Haar 归一线性 Fourier 模单位方向 e_k 与约定 conjugate 对齐。定义原实际 infinitesimal forcing 的因果响应核
    r_R(k,t)=E_μ <e_k,u_t^k>,
及动态响应
    χ_R(k,ω)=∫₀∞ exp(−iω t)r_R(k,t)dt.
实余弦/正弦等价，复方向只作线性组合。因果核是原 drift 受独立 infinitesimal forcing 的 Duhamel 变分，不作 fluctuation-dissipation 等同。原真实 μ 不变 + Poincaré 给
    ∫_s∞ E||u_t^k||² dt = V Var(P_s f_k)/2 ≤ C exp(−cs).
逐单位物理时间段 Cauchy，故
    ∫_T∞ |r_R(k,t)|dt ≤ C exp(−cT/2),
    ∫₀∞ t |r_R(k,t)|dt ≤ C.
第一式中取整至 ceil/floor T 只改变常数。由协作频移梯度界，M_q e_k=e_{k'} 且 M_q 等距，
    |r_R(k',t)−r_R(k,t)|≤C exp(Ct)|k'−k|^(1/8).
对有限时积分和统一尾拼接，选 T=c' log(1/|k'−k|)，得对所有实 ω、所有 |k|,|k'|≤1/2
    |χ_R(k',ω)−χ_R(k,ω)|≤C |k'−k|^γ,    γ>0.
再由 |exp(−iωt)−exp(−iω't)|≤t|ω−ω'|，
    |χ_R(k,ω)−χ_R(k',ω')|≤C(|k−k'|^γ+|ω−ω'|).
因此任意发散 L_R 和 T_R，任意固定有界 K,Ω，
    χ_R(K/L_R,Ω/T_R)−χ_R(0,0)→0
（取允许的格点序列）。这排除真正线性响应在长尺度低频的非平凡绝对缩放曲线或发散极点，不依赖代替为 Gibbs 或将涨落谱误当响应。没有声称 χ_R(0,0) 本身非零或所有 normalized ratio 均匀。谱、时间和响应三者一起支持**固定小负质量窗的非临界裁决**。

## 3. 不改变 Gate D 的严格边界

虽然这比“未发现增长”更强，当前窗 β* 的下界仍未知，无法排除原 .15625、.234 附近的移动临界点。相同有限尺度 R3 A/B 真 KL 排序不代替共同临界族的 θ。原确认的至少5 ξ、3 个 L/ξ、独立 z、奇异 EPR 和 J²/Jp 机制均没有因此自动满足。