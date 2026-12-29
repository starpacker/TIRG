# 原全电影后验在可移动解析内界面上的真实能量：nested low-history Doob 与 O(R) 界面平均

承接真实 two-full-movie martingale covariance 和矩形数学分块。此前实际 internal projection torque 的 B=P_L(eH)、η=P_H(eL) 不能只由 boundary rank 推能量小。这里对**可移动的解析内界面**给实际全路径加权的 averaged energy，保留原 B movie p_B/J_B；固定物理 UV 外边界不在此平均，原模型/仪器不改。

## 1. 同一物理场的 nested low histories

取固定 0<a<b<1，所有 outside box 的 high stiffness≥c（真实质量前提）。解析候选 L_m={k∈原硬球:||k||∞≤m}，m∈[ceil(aR),floor(bR)]∩Z，共 M≈R 项，H_m 余部。每个候选只是数学条件集，既不增加相机读数也不移动原 physical cutoff。对实际固定非零 mode e，乘 e 只移固定有限整数频率。凡跨 L_m/H_m 的 B_m 或 η_m 均由两侧 interface strip
    I_{m,e}={k∈原球: ||k||∞ 在 m 的固定 O(|e|) 邻域}
上的系数产生。令 Z_m=||P_(I_m) X||² engineering energy；对有限预定 e 可取联合宽度。逐场
    ||B_m||²+||η_m||²≤C_e Z_m,
    Σ_m Z_m≤C_e Z,   Z=||X||².
因为任何固定 Fourier 指标只属于 O(|e|) 个候选条带。这并不需要每个 mode 的 actual variance 上界或 Gaussian 相位。

令 U 是原真实 B film 的 bounded posterior mark，E U²=p²（物理分支按真实 mixture 常数转换），u_{m,t}=E[U|ℒ_t^(m)]；即使 U 有未来读数也合法。**在任何同一 t，ℒ_t^(m) 随 m nested**，故 u_{m,t} 是离散 m martingale，Doob L²
    E max_m |u_{m,t}|²≤4p²,   max_m|u_{m,t}|≤1.
这里不使用两个时间/空间过滤的 commuting 假设，也不宣称 sup_t sup_m has same bound。时间 t 的估计逐点成立即可。对第二个真实 film mark W_dir 及其低条件投影 v_{m,t}=E[W_dir|ℒ_t^(m)] 同样有 4J²。

## 2. 真实际 radial tail 将平均保留 p/J 而非全局无权能量

原 fixed-drive radial tail Z/R 的高端指数 R³。由逐场 strip overlap 与真实 m-max mark，逐时
    Σ_m E[u_{m,t}² Z_m(t)]
       ≤ C E[max_m u_{m,t}² Z_t]
       ≤ C R(p²+e^(−cR³)).
同理 Σ_m E[v_{m,t}² Z_m]≤CR(J²+e^(−cR³))，无权 Σ_m E Z_m≤CR。若 p,J 有预先独立有限幂下端，指数项可忽略。对任何确定性 nonnegative time kernel k_R norm₁≤1（包括 true normalized fast R^-2 kernel），同一计算积分成立，且不要求 m-specific histories 把高边界坐标可见。

由同一个非负归一化量求和（weights p^-2,J^-2），存在一个**数学内界面 m**，同时
    ∫ k_R E Z_m≤C,
    ∫ k_R E u_{m,t}² Z_m≤C p²,
    ∫ k_R E v_{m,t}² Z_m≤C J².
可并入有限多个实际 film marks/固定 e 并取共同 m（常数依赖个数）。这一步是数学存在性平均，不是按观测结果重新训练或挑一个实际仪器。若最后结论要求某个具体旧 L，则不可直接拿 averaged m 替代；须验证最后原物理 source decomposition 对所有这些 analytic cuts 都成立。尤其外 UV shell 固定，无此自由度。

## 3. 可直接支付的界面导数费

交叉 observable c_m=∫e L_m H_m 的 D_X c_m 恰由 (η_m,B_m) 组成，故 ||D c_m||²≤C Z_m。对上面选定 m 的原两个电影 marks，若 M_t=E[W_dir|ℐ_t] 有 diffusion m_t 且 ∫E||m_t||²≤J²（实际 martingale energy），则非归一化 fast kernel exp(−κR²(t0−t)) 下
    |∫ e^(...) E[u_{m,t} D c_m·m_t]dt|
       ≤ C p J /R
由 normalized kernel 的 E u² Z_m bound 与时间 Cauchy；之前用全场 Z=O(R) 获 R^-1/2 pJ。这里多一个 R^-1/2 真实内界面节省，仅作用于该直接 derivative。

对界面 c_m 的平方，|c_m|≤C Z_m 且 Σ Z_m²≤C Z²，类似平均可得同一 m 的 normalized kernel E[u² c_m²]≤C R p²（合并额外 normalized nonnegative weight）。所以 physical c_m/R 的加权均方≤Cp²/R。这不自动说明 engineering c_m 对目标已小；应按实际 normalization 使用。

## 4. 仍未付项

- 真 centered torque 中 δB·b_L 的条件第三 cumulant、与 projected cubic/low drift 的 joint energy。不能用两个独立 L² 均值直接估计一个三重相关，也不能用固定 t 的 Doob max 当作全 time max 做 path tilt。
- 固定实际 physical UV projection defect 不可沿 m 平均；它是原 sharp cutoff 的关键非局域候选。
- 解析 low history 与原 noisy camera posterior 的 between-history mean，以及选择同一 m 后其余 reached ledger 的统一性，尚独立未证。

这是原 actual low history 数学内界面的加权能量进展、对两电影 pJ 直接 derivative 的正幂抑制，不是整个 critical Jp 或 Gate D PASS。没有新 physical 数据或确认。
