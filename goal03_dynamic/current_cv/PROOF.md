# 用真实生成元消去低阶 Wick 项，联立支付余下四阶项

原三维连续主动稳态的全场流速满足 \(V=\mu\|v\|^2\le 1.188406296180087\)。沿用[原反馈计算](../hodge/sensor.py)的权、独立项及其全部前提时，两种相机的 KL 上端分别为 .014144776884552 和 .014029309508890 nat。这里仅重新支付反馈公式中的加权二次流平方项。没有改变反馈常数、物理模型、观测或帧距。这些静态改进不建立幂律。

## 1　真实稳态恒等式

用[二次流](../hodge/flow.py)和[伴随约定](../hodge_flow/PROOF.md)。记 \(Y=X-\beta e_0,\ \beta=.824,\ K_i=9|i|^2,\ q_i=K_i+2.974\)。比较高斯 \(\gamma\) 下 Y 协方差为 \(Q^{-1}\)。冒号以该协方差正规序。所有 123 个 Fourier 模包含共轭，对应正交实坐标。\(v=B-\nabla\log\mu,\ U=\delta_0 H\)。由 \(dU=dB\)，稳态流与梯度正交给 \(\mu(v\cdot U)=V\)，特别是 \(V\le\mu\|U\|^2\)。

考虑 \(P=\sum_o w_o|U_o|^2\)。全场取 \(w_o=1\)。相机输入 [sensor.json](../hodge/sensor.json) 的 hidden、visible、multiplier、independent 分别记 \(p_0,p_1,\lambda,t_0\)。原权
\[
 w_o=\lambda^2/[4(\lambda-p_0-(p_1-p_0)m_o)]
\]
中 \(m_o\) 在 \(K=9,18,45\) 分别取 \(1/3,1/6,1/12\)，其余为零。由 \(\mu(v\cdot U)=V\) 逐模完成平方即得反馈上端 \(t_0+\mu P\)（沿用原反馈先导不等式）。这里对 \(\mu P\) 的估价仅涉及固定多项式。

写 \(U_o=\sum_{i+j=o}u(i,j):Y_iY_j:\)，其中
\(u(i,j)=[(K_i-K_o)q_i+(K_j-K_o)q_j]/[50(q_i+q_j+q_o)]\)，球外输出为零。因此 P 的二阶有序系数为 \(c_i=4\sum_j w_{i+j}u(i,j)^2/q_j\)，常数为 \(\sum c_i/(2q_i)\)。四阶有序系数为三种配对的 \(w_{i+j}u(i,j)u(k,l)\) 平均，总动量为零。

物理生成元为 \(\mathcal L=\Delta+B\cdot\nabla\)。设
\[
 G=bY_0+\sum_i a_i |Y_i|^2,\qquad S=\sum_i a_i/q_i .
\]
取每个有符号轴置换轨道一个 \(a_i\)，包括零模及 81 壳的两个分轨。由平稳性和全阶矩，\(\mu(P+\mathcal L G)=\mu P\)。沿 [mixed](../mixed/PROOF.md) 记
\[
 e_0=.02\sum_i K_i/q_i-\beta(1+\tfrac12\sum_i1/q_i)-\beta^3/6,\qquad
 e_1=1.974-(\beta^2+\sum_i1/q_i)/2 .
\]
B 的 Wick 系数为零模常数 \(e_0\)、线性 \(e_1-q_i\)、输出 i 输入 j,k 的二次 \((K_j+K_k-K_i)/100-\beta/2\)、三次 \(-1/6\)。将 \(bB_0+2\sum_i a_i(1+Y_{-i}B_i)\) 正规序，得到 \(\mathcal L G\) 的有序系数。

|次数|系数|
|---|---|
|0|\(be_0+2e_1S\)|
|1|\(b(e_1-q_0)+2e_0a_0-2\beta S\)|
|2|\(b(K_i/50-\beta/2)+2a_i(e_1-q_i)-S\)|
|3|\(-b/6+(2/3)\sum_{i\in M} a_i[(\sum_{j\in M}K_j-2K_i)/100-\beta/2]\)|
|4|\(-\sum_{i\in M}a_i/12\)|

特别地，三次漂移与 \(Y_{-i}\) 的一次收缩产生二次项中的 \(-S\)。令二次项加 \(c_i\) 为零，解出 \(a_i\) 关于 \(b,S\) 的仿射式，代回一次项为零与 S 定义得到二元有理线性系统。[control.py](control.py) 解出后只对试探参数舍入至 \(10^{-14}\)，重新计入全部残差。全场一次、二次残余有序系数绝对值不超过 \(6.56\cdot10^{-13}\)。轨道总系数采用有序系数乘轨道大小和不同排列数。下文沿[上游程序](../hodge_flow/bound.py)用 \(10^{-6}\) 缩放及 \(10^{-24}\) 向外舍入。

## 2　三条位移腿的非均匀分配

沿[共同耦合](../zero_static/PROOF.md)取 \(W=X-Z\)，\(Z\sim\gamma\)，\(s=\|W\|,\ T=\langle W,KW\rangle,\ \rho^2=T+\epsilon s^2\)，令 \(R_j\) 上包 \(E\rho^2s^{j-2}\)。本节 \(\epsilon=.03\)。保留 \(R_2=\tau+.03(.247)^2,\ \tau=ET\le.086788\)，其余取[上游四阶](../weighted/PROOF.md)。对 \(P+\mathcal L G\) 的四次 Wick 块选三条 W、一条白化高斯腿。此项写为随机矩阵 \(A(\xi)\) 作用在单腿与双腿上，\(\xi=Q^{1/2}(Z-\beta e_0)\)。

固定高斯腿 g 后，对其余三条中的每条 i 作单腿候选，余下两条记 \(B_i\)。取
\[
 f_i=(.3+|\sum_{j\in B_i}j|^2)^{3/4},\qquad
 \theta_i=f_i/\sum_l f_l .
\]
程序直接使用 \(f_i\) 上舍入至 \(10^{-42}\) 的正数作定义，再精确归一。三种分配原来权重均为 \(1/3\)，此处各自改为 \(\theta_i\)。因三组收缩用的是同一向量 W，它们只差一次有序指标重排，故总值不变。这样削弱了双腿动量和为零的重块。

取 \(r=8\)，将矩阵系数除以
\[
 (K_i+\epsilon)^{(1-1/r)/2}
 \left(\epsilon+\tfrac12\sum_{j\in B_i}K_j\right)^{1/2}.
\]
正交实坐标下 \(A=\sum_\ell \xi_\ell A_\ell\)。用[混合四迹的动量分块](../triangle2/CROSS.md)，按单腿、双腿总动量分别累加矩阵系数平方。对于轨道总系数 C（已恢复原量纲）、轨道大小 o、模重数 \(n_j\)，每一种有标签的 g,i 选择对桶的总贡献为
\[
 \frac{C^2\prod_j n_j!}{o\,3!\,3q_g}
 \frac{(3\theta_i)^2}{(K_i+\epsilon)^{1-1/r}
  (\epsilon+\sum_{j\in B_i}K_j/2)} .
\]
相对均匀分配的倍率在平方前为 \(3\theta_i\)。这里单腿 i、高斯腿 g 和双腿多重集唯一恢复母项，重复位置具有相同倍率。由动量守恒，左右 Gram 的不同总动量块互相正交。每桶除以相应动量的群轨道大小后取最大值，分别上包
\[
 x=\|\sum_\ell A_\ell A_\ell^\top\|_{\rm op},\qquad
 y=\|\sum_\ell A_\ell^\top A_\ell\|_{\rm op}.
\]
总和上包 \(M_1=E\operatorname{tr}(AA^\top)\)。这些范数及桶上包可用酉 Fourier 坐标计算，实标准高斯分部仍在实坐标中做。

**矩阵矩递推。** 令 \(X_*=AA^\top,\ M_n=E\operatorname{tr}X_*^n\)。对 \(\sum_\ell E\xi_\ell \operatorname{tr}(A_\ell^\top X_*^{n-1} A)\) 作高斯分部，最右 A 被微分时贡献至多 \(xM_{n-1}\)。在每个样点取 A 的奇异基，平方奇异值为 \(\lambda_i\)，补零至共同维数，记 \(a_{ij}\) 为 \(A_\ell\) 在此基的元素。微分中间 \(X_*\) 的贡献对 \(u=0,\ldots,n-2\) 求和，包含
\[
 \lambda_i^u\lambda_j^{n-1-u}a_{ij}^2,\quad
 \lambda_i^{u+1/2}\lambda_j^{n-3/2-u}a_{ij}a_{ji}.
\]
第二类按两数平方平均，再交换 \(i,j\) 和 \(u,n-2-u\)，其总和至多为第一类总和。第一类求和时用 Hölder，在 \(\sum_{\ell ij}\lambda_i^{n-1}a_{ij}^2\) 和 \(\sum_{\ell ij}\lambda_j^{n-1}a_{ij}^2\) 间插值。因此
\[
 M_n\le M_{n-1}\left[x+2\sum_{l=1}^{n-1}
 (x^{n-1-l}y^l)^{1/(n-1)}\right].
\]
矩阵两个输入范数相乘，由 Jensen 至多 \(\rho^{2-1/r}s^{1+1/r}\)。对矩阵算子范数取 \(2r\) 阶 Hölder，再在 \(R_2,R_4\) 之间插值，三位移项上端为
\[
 (M_r R_2^{r-2}R_4^{r+1})^{1/(2r)} .
\]
没有假定 W 与高斯独立。[traces.py](traces.py) 在最大 \(\tau\) 得全场 .013019391367，原均匀分配四迹为 .036689656016。

## 3　让一阶和高阶共用真实耗散

其余高阶沿[Bochner 计算](../hodge_flow/PROOF.md)及[混合四迹](../triangle2/CROSS.md)。把在 \(\tau_{\max}=.086788\) 处的上端记 \(C_j\)，变化因子为
\[
 \left(\frac{\tau+\epsilon_j(.247)^2}{\tau_{\max}+\epsilon_j(.247)^2}\right)^{a_j}.
\]
纯位移二次块指数为 1，四次块三位移为 \(3/8\)，四次块两位移及三次块两、三位移为 \(1/2\)，其余为零。用各幂在 \(y=.92^8\) 处切线，得到全高阶上包 \(H_0+H_1\tau\)。注意切线作用的是**归一化后的因子底数**。每项先以上端 \(C_j\) 乘原非负幂，才对幂取切线。

沿[联合一阶](../mixed/PROOF.md)的 \(D,C\) 与比较力 R，写 \(r_0=.19\)，有
\[
 E W^\top(D-r_0 K-C)W+r_0\tau
 \le E(W\cdot R)+\gamma\|N\|_{\rm HS}^2 .
\]
因此将原推导的 D 换为 \(D'=D-r_0K\)，\(H=14,d=1.67\)，同步重算 J、\(Y=(D')^{-1}F\)、尾部与各阶收缩。\(F=\nabla(P+\mathcal L G)(Z)\)。各 \(J_i>0\)。平移恒等式中保留左侧的 \(r_0\tau\)，不再单独优化 t。沿原记号得到
\[
 E(W\cdot F)+\frac{r_0}{2t}\tau
 \le \frac{A_*}{2t}+\frac{tB_*}{2}+C_*+\Delta_* .
\]
这里 \(A_*,B_*\) 是原 intercept、quadratic，\(C_*,\Delta_*\) 是 R1_center 上端与 delta_N2_correction。原脚本在缩放量上工作，后三项的恢复倍数依次为 \(10^{12},10^6,10^6\)。取 \(t=r_0/(2H_1)\) 恰好消去未知 \(\tau\)，始终用有理数 t。全场各项上端为 .096830496634 和 .036760800217，加上比较高斯常数 1.054814999331。与原始分项价格的差异来自同一耦合上的真实耗散约束。

## 4　复算和局限

在仓库根依次运行以下脚本，对应回执为 [full.json](full.json)、[weighted.json](weighted.json)、[shift.json](shift.json)。

    python -B goal03_dynamic/current_cv/control.py
    python -B goal03_dynamic/current_cv/weighted_control.py
    python -B goal03_dynamic/current_cv/shift.py

前两份保留均匀分配、逐项支付的对照。最后脚本使用前两份的高阶上端，重建参数和轨道表，代入非均匀分配以及联立耗散。数值以有理数和向上整数根重算。除明示输入，未重抽样或新增秩事件。全部结果保留[共同位移预算](../weighted/PROOF.md)的条件风险与数值假设。未截断真实稳态矩方程。针对原制备和离散时间过程，初态及步差均尚未由这里支付。相机反馈上端另依赖上游反馈论证，不能仅凭全场 V 宣称已通过验收。
