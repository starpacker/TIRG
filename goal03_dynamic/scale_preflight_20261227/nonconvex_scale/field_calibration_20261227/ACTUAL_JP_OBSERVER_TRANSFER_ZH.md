# 真实 Jp 投影与两相机同预算的统一 Hilbert 空间
继续实际 weighted parity identity：w=½log(ρ+ρ−/μ0²), a_w=1−d², Vs=d Va−a_w∇w。物理模型、相机、原固定帧距、数据权限均不变。该页将 exact short-gap 机制转成一个真正需要验证的 operator matching；不宣称已得 Wilson amplitude 或 Gate D。

定义 H_R=L²(a_wρ_s;全场向量)，U_R=Va/a_w（finite-R weighted moment 已由实际四次尾核验）。Π_w 是 H_R 对 weighted-solenoidal vector fields（gradient closure 的正交补）的投影。真实 Vs,Va 在 ρ_s 下无散。
每个相机 C 定义 detector scalar/vector 测试空间 F_C=L²(q_C; R^6)，q_C 是真实 even reference ρ_s 的平均五帧噪声 Γ_C/5 单时刻读出（短时间 coalescent）；真实 lift
 L_C f=Π_w Cᵀ Γ_C^-1/2 E[f(Y_C)|X].
投影与条件 Jensen 给 ||L_C||≤||Cᵀ Γ_C^-1/2||，不额外假定 uniform R。R 物理 parity 作用下 a_wρ_s even，Π_w 交换 parity。A 的 lift 全为 even，B lift 可取 odd sector。M_d 为 H_R 上乘以真实 d 的 selfadjoint bounded operator，||M_d||≤1。

真实 exact short-gap mixed A 与 B odd current 向量：
 S_A=L_A^* M_d U_R, B_o=L_B^* U_R.
证明：测试 f 利用 weighted projection identity Eρs Vs·W=Eρs d Va·Π_w W；B odd current Eρs Va·W=Eρs Va·Π_w W（真 Va 无散），无需再引入不同 underlying current。两相机 short-gap coefficients 分别 20||S_A||² 与 20||B_o||²（B total 另有已证非负项）。

注意，global ||Vs/sqrt(a_w)||≤||d Va/sqrt(a_w)|| 不能推出 A<B，因为 B 只见 U 的部分方向，且 d 的全场不对称可能 extensive。真正待证的是 M_d L_A 的 odd test subspace 与 B 及真实 RG eigenoperators 的 overlap。一个具体充分而非牵强的 normal form：
 M_d L_A=p_R L_B T_R+E_R
其中 p_R 必须由**独立物理质量/场/能量 operator matching**确定，T_R:F_A→F_B 有界，E_R 只要求在真实 U_R 上有小投影
 ||E_R^* U_R||=o(|p_R| ||B_o||).
若还有 ||T_R^* B_o||/||B_o|| 上下有界非零，则 ||S_A||/||B_o||∼|p_R|（同阶）；结合 B other sector relative bound、uniform fixed-lag expansion、p_R∼R^−(Δ_E−Δσ)，即得 θ_A−θ_B=2(Δ_E−Δσ)。可用实际 stationary moment dual 逐项测试物理 operator matching，不以 A/B 比值定义 p_R。此前 hidden parity kernel 反例正说明不能无条件把所有 M_d L_A 投入 B 可见空间。实际 E_R 的真实小量性、独立匹配及有限原 lag 仍未证明；此页仅复用已有严格 identities 给精确的 low-observer target。Gate D NOT PASS。

### 全场 entropy production 的 exact nonnegative split（不等于相机 KL）
由 weighted Pythagorean E|Vs|²/a_w+E a_w|∇w|²=E d²|Va|²/a_w，原两 parity-partner 的 stationary EPR 平均（实际二者相等）为
 EPR=Eρs[(|Va|²+|Vs|²−2d Va·Vs)/a_w]
    =Eρs[(|Va|²−|Vs|²)/a_w]
    = **Eρs |Va|²+Eρs a_w|∇w|²**.
这是无显式 a_w^-1 的两个非负物理贡献，且 EPR=Eρs b1·Va（真实 weighted-divergence cancellation）。也给 Vs 自身 weighted energy 的精确控制，但不等同上面 B 的可见奇流 Hilbert norm。全场熵产与原有预算 movie KL 区分，是信息指数有望不同于普通耗散指数的关键之一。
