# Gap 内 signed-current 的精确常数 + Fisher stress 形式及零均值时间滤波

接续 242ce0c 的真实 signed-gradient PDE。利用 actual forward/reverse 左右预测的半群相容性，可进一步**在每个 gap 内完全消除未知 strain 时间导数**，不需其随机联合 Fisher 上界。该结果是实际时间 Fourier（不等于 H eigenfrequency）上的定向控制。

对任意有界整部电影 W，真实 gap 左/右条件 likelihood l,r 与上一证明相同。记
  K_W(t)=∫ W ⟨∇l,∇r⟩_ρ dl_record dr_record,
  j_W(t)= Eρ[v·(G_R−G_L)] =2∫ W ⟨l,A r⟩dl dr.
因为 l=P^†_(t−t_i)l_i,r=P_(t_(i+1)−t)r_end，并且 L 与自己半群交换，
  c_i=∫ W ⟨l,L_+ r⟩ dl dr
     =∫ W ⟨l_i, L_+ P_h r_end⟩ dl dr
在完整开 gap t 上为常数；它就是只改变第 i 个 gap 长度 h、其他观测协议保持的数学时间导数 ∂_(h_i) E W。由 L_+=−H+A，
  **j_W(t)=2 c_i+2D K_W(t)**.
亦可由上一 j'=-2D E[Dv:ℳ] 与
  d/dt K_W(t)=−(1/D)∫W ⟨l,[H,A]r⟩=−E[Dv:ℳ]
直接验证。对 a 插值用 aA 替换，基准 v 的 pairing 需保留 a 权；本式 a=1 对真实当前严格成立。

因此每 gap 任意确定性零均值时间权 w(t)，不需要证明未知 strain 联合估计：
  ∫_gap w j_W dt=2D∫_gap w K_W dt.
连同前次 Doob 与条件独立，K_W=E[s_L·(a_R−G_R)]，D∫ E||s_L||² ≤ Σ C_j，而 D∫ E||a_R−G_R||² ≤ .5 Var W，故
  |∫_0^T w j_W dt|≤ 2||w||∞ sqrt((Σ C_j) Var W /2).
这在**每一 gap 零平均**时严格，对中性不同源 score products 不要求非零空间电荷；若 n 增加、Var W bounded、每帧 SNR cap，积分为 O(sqrt n)，时间平均 O(1/(h sqrt n))。

对一般频率 w=exp(-iωt)，分解 w0=w−gap average 与 gap mean；|mean|≤2/(|ω|h)（等距帧），||w0||∞≤2。另由精确 signed Doob budget，
  ∫|j_W|dt≤ sqrt(T E||v||² · 2Var W/D),
且 Σ h |c_i| ≤ .5∫|j|+D∫|K_W|。因此
  |(1/T)∫_0^T exp(-iωt)j_W dt|
    ≤ C sqrt(n Var W)/T + C/(|ω|h) sqrt(E||v||² Var W/(D T))
（|ω|h≥1，C 计入固定相机 capacity）。真实 E||v||²=O(1)，D~b^-3,h~b^z，固定 n 时，|ω|~b^-β 第二项 O(b^{β+(3−3z)/2})，第一项 O(b^-z)；z≈2 时 β<1.5 的实际 temporal Fourier 平均配对得到衰减。n 成本显式，若再有逆 ω 需要重新乘，不能忽略。

严格限制：电影 likelihood directional derivative 本身对应 w=1 的零频积分，c_i 项不会被消除。以上作用于非零时间频率或 gap-zero-mean 时间源，不等价于真实 H 的低逆谱权或完整 KL signed sum。需要协作方的实际频域表达式确认这一时间滤波是否恰为要控制的 signed 贡献；不能将已衰减的非零频直接推断为 θ>0。零频常数 c_i 是真正观测的 gap dependence，仍是关键。没有新物理模拟、确认或 Gate PASS。
