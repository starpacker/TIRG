# 四阶密度中心与反向标记的联合定价

固定三维连续稳态下，相机三壳的反向速度代价可直接用密度误差控制。对至少五条普通均匀腿的曝光内历史，动态费从 1.234639 降至 0.734523，单位为 $10^6 E[O_\Sigma]/h^2$。这是同一段历史的替换上界。没有新增抽样、物理轨迹或确认读取。其余历史、同刻项、物理准备和时间步误差仍需另计。

## 一　对任意源的带约束二次式

沿用[四阶试探](../density_adjoint4/PROOF.md)的记号。真实密度 $r=d\mu/d\gamma$，比较高斯 $\gamma=N(.824 e_0,q^{-1})$，$q_i=K_i+2.974$，$K_i=9|i|^2$。取正 OU 算子 $H$，真实生成元 $L=-H+D_{\rm drift}\cdot\nabla$，$2V=\delta_\gamma D_{\rm drift}$。以下内积均按 $\gamma$。以原 $10^{-12}$ 格的四阶多项式 $g$ 为试探，$R=L_\gamma^*g$，$e=r-g$。由 $\gamma e=0$ 和 $\gamma rLe=0$，
\[
 \gamma|\nabla e|^2-\gamma Ve^2=\langle e,R\rangle .
\]
这里 e 的测试和分部沿用[原尾性](../density_form/PROOF.md)的截断极限。无需 g 为概率密度或满足精确稳态。

令 $D=H-144+146.88\Pi_0$，$D_\alpha=D+\alpha H\,{\bf1}_{\lambda>144}$，$\alpha\ge0$。
$B$ 为[频带 144](../density_high/REPORT.md)的 7959 个稳态检验列，$B^*r=0$。
故 $G_\alpha=-B^*D_\alpha^{-1}B\succeq-B^*D^{-1}B\succeq M\succ0$，其中 M 是原有理下阵。
对任意有限源 F 和 $k>0$ 记
\[
 v=B^*D_\alpha^{-1}F+2kB^*g,\qquad
 C(F)=\langle F,D_\alpha^{-1}F\rangle+v^\top M^{-1}v .
\]
则
\[
 4k(\langle e,F\rangle-k\langle e,D_\alpha e\rangle)\le C(F). \tag{1}
\]
确实，$x=e-D_\alpha^{-1}F/(2k)$ 满足 $B^*x=-v/(2k)$。
减去 $D_\alpha^{-1}BG_\alpha^{-1}v/(2k)$ 后在约束核上。该核和这 7959 个负方向正交，$D_\alpha$ 的负指标恰为 7959，故核上二次型非负。完成平方即得式 (1)。
所有 F 的常数均可任取，本次设 $F_0=-.55$，直接项与逆项同时使用这一值。

## 二　反向标记

对全体非零壳或子集 S，定义
\[
 \xi_i={\bf1}_{K_i\in S}\frac{4K_i}{q_i^2},\quad
 N_S(f)=\sum_i\xi_i\|\partial_i f-U_i f\|_2^2,\quad
 P_S=(H_\xi+Z_S)g ,
\]
其中 $H_\xi=\nabla^*\xi\nabla$，$Z_S=\sum_i\xi_i|U_i|^2-\delta_\gamma(\xi U)$，U 为[显式二次流](../density_current_check/PROOF.md)。
实坐标平方和等于正负 Fourier 指标的共轭平方和。
取[补偿形式第二行](../density_current_delta/PROOF.md)的
$w=1.35,\ b'=106.019363906016475/2,\ \eta=.6075$。
对任意 S 都可保留同一形式
\[
 \gamma f(b'+\eta H-V)f\ge wN_{\rm all}(f)/2\ge wN_S(f)/2 .
\]
删壳仅发生在此式最后一步，原形式所需的补偿迹和参数全部不变。
令 $k=b'/144,\ \alpha=(1-\eta)/k-1>0$。非恒定行上 $(1-\eta)H-b'\ge kD_\alpha$。于是
\[
 wN_S(e)/2\le\langle e,R\rangle-k\langle e,D_\alpha e\rangle.
\]
极化给 $N_S(r)=N_S(g)+N_S(e)+2\langle e,P_S\rangle$。
把交叉在投影前合入，式 (1) 给出
\[
 \boxed{N_S(r)\le N_S(g)+C(R+wP_S)/(2kw)}. \tag{2}
\]
常数仍按第一节重置。高斯积分只用于计算投影。式 (2) 左侧涉及真实稳态，不是弱驱动近似。

## 三　精确 Wick 系数和收缩

沿用原 [R 源记号](../density_adjoint4/PROOF.md)。I 是定向非降序动量词，$m_I=\prod_j n_j(I)!$，$c_I=\prod_{i\in I}q_i^{-1}$，$o_I$ 为带符号轴置换轨道大小。对称标量的有向系数指该 Wick 单项式系数乘 $m_I$，换成归一轨道系数再乘 $\sqrt{o_I c_I/m_I}$。记 g 的有向系数为 $G_I$，$Z_S$ 的为 $z_I$。若 $p=a+b$ 在球内，写
\[
 C_p(a,b)=\frac{q_a(q_a-q_p)+q_b(q_b-q_p)}{50(q_a+q_b+q_p)} .
\]
零输出 $\xi_0=0$，球外输出取零。由 U 的二次 Wick 式，零、单、双收缩给四、二、零阶，高斯负散度给三阶。按[原有序核](../density_current_check/PROOF.md)乘各阶阶乘得到
\[
\begin{aligned}
 z_0&=2\sum_{a,b}\xi_{a+b} C_{a+b}(a,b)^2/(q_a q_b),\qquad z_1=0,\\
 z_{a,-a}&=8\sum_b \xi_{a+b} C_{a+b}(a,b)^2/q_b,\\
 z_{a,b,c}&=-2\sum_{\rm cyc}q_a\xi_a C_{-a}(b,c),\\
 z_{a,b,c,d}&=8\sum_{(i,j)|(k,l)} \xi_{i+j} C_{i+j}(i,j)C_{k+l}(k,l).
\end{aligned}
\]
末行有三个无序二分。式中 $z_0$ 单指空词常数。

[low.py](low.py) 在零至五阶求
\[
 \widehat P_H=G_H\sum_{i\in H}q_i\xi_i+
 \sum_{I\sqcup J=H}\ \sum_{\substack{\mathrm{mom}(A)=-\mathrm{mom}(I)\\
 |A|\le4-\max(|I|,|J|)}}\frac{c_A}{m_A}\,z_{I+A}\,G_{J+(-A)} .
\]
第一层按标签拆分 H。内层为非降序收缩词，$-A$ 逐腿取反。系数 $1/m_A$ 来自共享的无序收缩边，剩余标签恰好抵消原有向系数中的阶乘。低阶取公共分母作整数和，$\langle U_H,P_S\rangle=c_H\widehat P_H$，这里 $U_H$ 为标量 Wick 词的轨道平均。因 g 至多四阶，同时精确得到 $N_S(g)=\gamma gP_S$。

高阶 6 至 8 只有无收缩和六阶的一条共享边。[polar.c](polar.c) 在每个 [原整数 R 词](../density_adjoint4/integer.c)上额外加入
\[
 w\sum_{\substack{I\sqcup J=H,\ \mathrm{mom}(I)=0\\2\le|I|,|J|\le4}} z_I G_J
 +{\bf1}_{|H|=6} w\sum_{\substack{|I|=3,\ I\sqcup J=H\\p=\mathrm{mom}(I)\ \mathrm{in\ ball}}}
 z_{I+(-p)}G_{J+p}/q_p .
\]
特别地 $p=0$ 时两类贡献都保留。支集与 R 的原拆分相容，原标签计重不动。源超过八阶恒为零，真实密度没有按阶截断。

[fixed.py](fixed.py) 在临时文件内插入上述核，两条变换均检查定位唯一。$w z_I$ 取 $10^{-15}$ 最近格，逐项核验绝对值不超过 100。$|G_I|\le1$。每个无向对合并两项后整除向零，六阶新增至多 $15+2\cdot10=35$ 次，七、八阶至多 35 次。每个附加有向项的系数舍入至多 .0005 个 $10^{-12}$ 格。与原 R 合计仍小于 200 个振幅格。最大附加乘积小于 $2\cdot10^{17}10^{12}500$，按有符号 128 位计算。六、七、八阶最大附加振幅依次不超过 $7000,7000,7000$，和原上限合并后仍在 $10^{17}$ 格内。原程序另逐次检查平方累加和上限。直接项按正分母用平方上端，负分母用下端。逆项用原低频矩阵的精确整数作用和正定余量包住试解误差，细节同[原算术证明](../density_adjoint4/PROOF.md)第四节。

[audit.py](audit.py) 改成先求 $g^2$ 的低阶系数，再取 $\gamma Z_S g^2$ 与梯度项。两种 S 与原 $N_S(g)$ 的上舍入结果一致。每种另以 222 个确定性闭合高阶词直接枚举全部标签和动量守恒，用分数核对新增项，误差均不超过 16 个格，见[独立收缩回执](audit.json)。

## 四　另取一个质量项，降低真实密度方差

改用[未加标记的补偿形式](../density_compensate/energy.json) $b=43.27802432937124,\ \eta=.632310375$。
选 $k=.357,\ d=144k-b>0,\ \alpha=(1-\eta)/k-1>0$。
因 e 无常数项，
\[
 d\|e\|_2^2+k\langle e,D_\alpha e\rangle
 \le (1-\eta)\langle e,H e\rangle-b\|e\|_2^2\le\langle e,R\rangle .
\]
将 $\|r-1\|_2^2$ 的交叉项移入式 (1)，得到
\[
 \boxed{\sigma^2=\|r-1\|_2^2\le\|g-1\|_2^2+C(R+2d(g-1))/(4kd)}. \tag{3}
\]
[mass.py](mass.py) 复用原 R 的六至八阶分箱，只重算低阶、分母和新的频带向量。式 (3) 与式 (2) 是同一真实密度的独立上界，可同时使用。

## 五　数值和适用范围

|证书|直接项上端|逆项上端|最终上端|
|---|---:|---:|---:|
|[全场](checked.json)|−15.525851710108107719|16.9375002272176385|$N(r)\le1.9323143731811246$|
|[相机三壳](camera_checked.json)|−15.542374329730726323|16.9121759991273290|$N_{\{9,18,45\}}(r)\le1.7488707040416346$|
|[密度方差](mass_checked.json)|−14.904926752187738422|16.5856163938768522|$\sigma\le.4251917227372341$|

[相机三壳核](camera.py)按 $K_i\in\{9,18,45\}$ 计入全部正负方向，不改变传播和相机。对 [原有 A、T、G](../density_multiplier_t/checked.json) 和[余速球公式](../density_current_delta/PROOF.md)第三节，标记只占这些壳，故 Cauchy 的第一个因子只需三壳范。原反向项、余速球与显式中心分别至多 .5151913630898918、.1616188959211177、.0577121033689755。其和至多 .7345223623799850。未求新的 A 或 T 半群核。独立静态与历史价格可以相加，若要共享静态投影和反向项的同一平方余量则需另作联合推导。不能由此判定全部读出的符号、方向 KL 或 Gate D。

## 复算

在根目录执行。第一行进行独立收缩核验。第二行另依次核对三组源、逆矩阵作用和费用。使用已建[频带 144](../density_high/REPORT.md) 目录作为参数，及原生 C 编译器和上游依赖。方差源读原 [R 分箱](../density_adjoint4/fixed.json)，若需从头重建该输入可先运行原四阶程序。

~~~powershell
python -B -X utf8 goal03_dynamic/density_mark_center/verify.py
python -B -X utf8 goal03_dynamic/density_mark_center/verify.py $band
~~~
