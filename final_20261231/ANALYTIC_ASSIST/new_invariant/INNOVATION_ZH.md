# 单个长波也成立的有号创新关系

沿用[真实滤波推导](FILTER_ZH.md)。这次允许 $Y=P_L X$ 为**任意**固定正交坐标组，包括只观测零模。$h=P_L b$，$B=P_L\mathcal W$，$\mathcal Y_t=\sigma(Y_s:s\le t)$，取双边稳态，$\hat h_t=E[h_t\mid\mathcal Y_t]$，$r_t=h_t-\hat h_t$。这里 $r_t$ 表示低漂移不可预测部分。下面不要求未观测块收缩，不改变物理轨道。结论也不将理想连续观察等同于原电影。

**结论。** 任意盒、整个质量窗 $0\le\beta\le.234$，有
$$
 0\preceq S_r(\omega)\preceq 8D\,I_L\quad\text{几乎处处},\qquad D=V^{-1}.       \tag{1}
$$
这是整条频谱的算子不等式，包括零频附近任意窄的频带，常数不乘观测维数。时间谱采用协方差的 Fourier 变换，单位白噪声的谱为 1。更强的有号关系见 (3)–(5)。对单个规范实 Fourier 模或固定有界测试，另有逐时
$$
 E|r_t|^2\le C D^{2/3}.                                                 \tag{2}
$$
(1) 约束低频集中的可能性，(2) 不需要选时间带宽。两者独立于深负质量的临界判决。

## 1. 真实创新和原驱动不能当作独立噪声

在任意有限区间定义创新增量
$$
 dI_t=(dY_t-\hat h_t\,dt)/\sqrt{2D}=dB_t+r_t\,dt/\sqrt{2D}.
$$
$I$ 对 $\mathcal Y$ 是标准 Brownian 增量，由投影的鞅性和路径二次变差可知。$B$ 在全滤过是 Brownian，通常在 $\mathcal Y$ 中不可见。对任何 $\mathcal Y$ 可预测、平方可积的实向量过程 $f$，先在有限区间上定义
$$
 U=\int f\cdot dI,\quad W=\int f\cdot dB,\quad R=\int f\cdot r\,dt .
$$
两个积分的二矩都等于 $E\int |f|^2dt$。按同一简单适应过程作逼近得到 $R=\sqrt{2D}(U-W)$。有限区间上普通积分至少一范数收敛，右侧又给二范数收敛。故
$$
 E[R U]=-E[R W]=\frac{E R^2}{2\sqrt{2D}}\ \ge 0,\qquad
 E R^2\le8D E\int |f|^2dt .                                            \tag{3}
$$
同一关系允许低历史决定的停时、方向旋转和增益。若从某一时刻开始只观察本段轨道，或再把起始全场交给观察者，用对应条件漂移也成立。

取确定性 $f$。谱测度存在，因为 $r$ 二阶平稳，可用同一套过去轨道的可测函数平移构造，时间平移在平稳连续路径的二范数上强连续。由 (3)，平稳协方差的二次型在 $L^2(\mathbb R;L)$ 上为正且不超过 $8D$ 倍恒等算子。等价地，用 Fourier 变量下任意光滑紧支测试并作极化，谱测度绝对连续且满足 (1)。即使在 $\omega=0$ 不指定点值，任意有限时长归一化功率和任意非负平滑带宽平均也有相同上界。

## 2. 复频率的联合有号界

置 $R(s)=E[r_{t+s}r_t^\top]$，对 $\Re z>0$ 令
$$
 H(z)=\frac1{2D}\int_0^\infty e^{-zs}R(s)\,ds .
$$
则
$$
 \boxed{\quad \|I_L-H(z)\|_{\rm op}\le 1,\qquad
 H(z)^* H(z)\preceq H(z)+H(z)^* .\quad}                                \tag{4}
$$
证明只需在非重叠区间上核对协方差。对 $t>s$，$r_t$ 与过去创新增量正交，故
$E[r_t dB_s^\top]=-R(t-s)ds/\sqrt{2D}$，而 $r_s$ 与未来 $dB_t$ 正交。于是 $E[dI_t dB_s^\top]$ 的核为恒等白噪声核减去 $1_{s<t}R(t-s)/(2D)$。以上增量式为先对区间积分的恒等式，有限变差项不在对角产生奇异测度。以 $\sqrt{2\Re z}\,e^{-zt}$ 在正半轴上分别对 $dI,dB$ 做滤波，两输出的协方差各为恒等阵，相互协方差恰为 $I_L-H(z)$。矩阵 Cauchy 即得 (4)。

对 $e$ 为单个实观察坐标，$z>0$ 时有 $0\le H(z)\le2$。这一区间允许 $H=1$，所以只由此结论还不能在零频排除完全消磁。尤其不能把滤波残差的谱上界当作外场响应的正下界。

## 3. 与低历史平移得分的关系

为说明有号约束，再取有限时段和交出初态的 $\mathcal Y$，与[低得分公式](LOW_SCORE_ZH.md)相同。对任意可预测低控制 $f_s$（在 $\mathcal Y$ 适应），令 $W_s=\int_0^s f\cdot dB$。$E[W_T\mid\mathcal Y_T]$ 的创新系数为
$$
 f_s+C_s,\qquad C_s=\frac{1}{\sqrt{2D}}E[r_s W_s\mid\mathcal Y_s].
$$
用鞅表示和正交分解，得到
$$
 \boxed{\ -2E\int_0^T f_s\cdot C_s\,ds
       = E\int_0^T |C_s|^2 ds+E\operatorname{Var}(W_T\mid\mathcal Y_T)\ .\ } \tag{5}
$$
因此纯可见低噪声控制的后验修正与控制本身的总配对必为非正。真正的低路径位移产生的 $p=\dot v-Db\,v$ 一般含高驱动分量且不只看低历史，不能把 (5) 的特例用于整个 $p$。在完整问题中必须保留[低得分公式](LOW_SCORE_ZH.md)式 (1) 的协方差。

## 4. 单坐标逐时上界

取 $Y=\langle e,X\rangle$，$\|e\|_2=1$ 且 $\|e\|_\infty,\|\nabla e\|_\infty$ 一致有界。$h=\langle e,b\rangle$。由 [R108](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_108_CONDITIONAL_EXPONENTIAL_DRIFT_FORM/REPORT_ZH.md) 的正时刻漂移、四次势矩界，稳态有 $E(\|b\|^4+\|X\|_4^8)\le C$。直接微分，
$$
 \partial h=(-9K+\beta)e-P(X^2 e)/6+
             2aP(e KX-\nabla e\cdot\nabla X),\qquad
 D\Delta_X b=-(DN/3) X+2aD\,\mathrm{tr}(K)e_0 ,
$$
其中 $e_0$ 为常量方向。于是 $E\|\partial h\|^4+ E|Lh|^2\le C$，$Lh=\partial h\cdot b+D\Delta_Xh$。Itô 给 $E|h_t-h_s|^2\le C[(t-s)^2+D(t-s)]$，$t>s$。以 $(Y_t-Y_{t-\delta})/\delta$ 预测 $h_t$，最优条件误差不超过其误差，
$$
 E|r_t|^2\le C(\delta^2+D\delta+D/\delta).
$$
取 $\delta=D^{1/3}$ 得 (2)。把更多坐标也交给预测者只会降低单坐标均方残差。若仅交出初态和有限低历史，(2) 在 $t\ge\delta$ 同样成立。

## 5. 长时间尺度上剩余的可能性

对任意单位方向和确定性时间核 $f$，原低方程中隐藏漂移的积分与热噪声的积分分别在二范数中至多为 $\sqrt{8D}\|f\|_2$ 和 $\sqrt{2D}\|f\|_2$，两者之和的二范数**恰为** $\sqrt{2D}\|f\|_2$。这里联合抵消严格来自 (3)。任何由同一历史决定的核仍有对应的均方等式。

若 $s_R^2=\operatorname{Var}Y_0$ 且 $\chi_R=Vs_R^2\to\infty$，则对任意 $t_R=o(\chi_R)$，
$$
 \frac{Y_{t_R}-Y_0-\int_0^{t_R}\hat h_s ds}{s_R}\to0
 \quad\text{于二范数}.
$$
两部分噪声分别也趋零。若 $\chi_R/V^{1/3}\to\infty$，则由 (2) 还有 $(h_t-\hat h_t)/s_R\to0$ 于二范数。以上均为真实历史可预测性的结论，不限制 $\hat h$ 经长时低反馈放大的大小。不能由它们宣布临界点存在或不存在。
