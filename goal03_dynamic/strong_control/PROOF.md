# 连续可见路径在任意正时长的严格信息损失

原三维有限盒中，即使连续、无噪声地看完原相机的可见模，A、B 仍各自严格损失一部分全场方向信息。以下给出的数字沿用既有静态矩证书的条件。记 $I_O(T)$ 为从连续主动稳态出发的可见路径和倒序路径的 KL，$V=\mu\|v\|^2$ 是**真实**全场方向 KL 率。原两台相机各自的任何等间隔对称取帧与独立同分布读出噪声均由数据处理继承上端。

|相机|所有 $T>0$ 的 $I_O(T)/T$ 上端|所有 $T>0$ 的 $V-I_O(T)/T$ 下端|原五帧上端，nat|
|---|---:|---:|---:|
|A|1.138219306580489|.000019699288324|.006779572721265|
|B|1.137450099028616|.000051480923832|.006735779795876|

前两列使用两种可行的常强度控制。第二列中的差额直接以 V 为基准。第一列小于全场上端 $V_{\max}=1.171431071342110$，单靠这一比较不能推出差额。五帧列使用另一种短时反馈。这里的单位时间上端也控制长时上极限，无需假设信息率极限已经存在。

## 1　全域控制的路径证书

按[原反馈复核](../feedback_cost_review/REVIEW.md)记 $O,H=I-O$ 为可见和隐藏正交投影，$K=-\Delta_{\rm space}$，真实漂移为 B，逆向漂移为 $B-2v$。取 $U=U_f$ 为[原二次流](../hodge/PROOF.md)，$E=v-U$。已有 $E$ 为梯度，$\mu E\cdot v=0$，从而
$$
 V=\mu\|U\|^2-\mu\|E\|^2,\qquad
 \sqrt{\mu\|E\|^2}\le\tau,\qquad \mu\|U\|^2\le V_{\max}.
$$
右边两个常数沿用 [force_cv](../force_cv/checked.json) 的 norm_upper 与 [rescale](../channel/rescale.json) 的 full.upper。以下 $\langle\cdot,\cdot\rangle$ 在未注明时表示对原倒序路径 X、物理时间 $[0,T]$ 归一化积分的 Hilbert 内积，空间采用实正交规范。静态向量的该内积就是稳态内积。

从倒序 X 构造 $Y=X+2d$，$Hd=d$，记 $\Delta B=B(X+2d)-B(X)$。对 $\lambda\ge0,\ 0\le y(t)\le1$ 取
$$
 d'=H\Delta B/2 +yHU(X)-\lambda d,\qquad d(0)=0.
$$
使用完整漂移，无场强开关。由 [burn_plus](../burn_plus/) 的三维导数耗散沿线段积分，$P=I+.5127K$ 满足
$$
 d\cdot\Delta B/2\le-d\cdot P d.
$$
因此隐藏方程有全时解，且常值 y 时
$$
 \langle d,(P+\lambda)d\rangle\le y\langle HU,d\rangle. \tag{1}
$$
此处丢掉的是非负末态 $\mathbb E\|d(T)\|^2/(2T)$。平稳性和 Minkowski 给
$$
 (\mathbb E\|d(t)\|^p)^{1/p}\le u_p g(t),\quad
 g'=y-(1+\lambda)g,\quad g(0)=0,\qquad
 u_p\ge(\mu\|U\|^p)^{1/p}.
$$
给定 X 的驱动下局部 Lipschitz 与此逐路径范数估计保证适应性和非爆炸。只使用 X 的平稳性。

令 $M=O\,DB(X)H,\ \alpha=HU,\ w=y\alpha-\lambda d,\ Z_o=O\Delta B/2=Md+R$。直接相减，Y 相对正向漂移多出 $-2(v-w+Z_o)$。噪声系数 $\sqrt2$，故
$$
 I_O(T)/T\le \|v-w+Z_o\|^2. \tag{2}
$$
具体可在累计控制能量达到 n 后改接无控制正向解。对停止控制作 Girsanov，初态不变，受控到正向路径熵由停止前能量上界。原测度下能量可积，故停止事件概率趋零，由熵下半连续和 $OY=OX$ 得到 (2)。倒序是可逆对合，交换 KL 两参数不改变本题数值。全场取 $d=0$ 给上端 $T V$。反过来把两种全场路径都停在 $\int_0^t\|v(X_s)\|^2ds$ 到达 n 或到 T 时，先到者为准。由[得分的光滑性与局部有界性](../../research159/proof.md)，停止 Girsanov 的似然是该停止路径的函数，停止路径的 KL 等于倒序律下停止前的期望累计能量。数据处理和单调收敛给全场下端 $T V$。

对常值 y 取 $g_*=y/(1+\lambda)$。由[已复核的可见多项式各项](../feedback_cost_review/REVIEW.md)和 [joint 的 rates](../joint/control_kl.json)，取其中 linear、quadratic、cubic 三个向上舍入率 $A,B_2,B_3$，有
$$
 \|R\|\le r_*=(B_2+B_3g_*)g_*^2,\qquad
 \|Z_o\|\le z_*=Ag_*+r_* .
$$
这些项来自 $OX d^2$、$O|\nabla d|^2$、$O d^3$ 和 $Md$ 的空间估计与 Hölder，只需将原反馈的位移范数上端换成上述新 g。原隐藏开关尾项为零。定义 $o_2=\mu\|OU\|^2\le.14465142964583984119$，来自[可见静态投影](../vis_flow/PROOF.md)。

## 2　同时处理反向得分和隐藏阻尼

取 $c>1$。由 $2\langle E,-w+Z_o\rangle\le\|E\|^2/(c-1)+(c-1)\|-w+Z_o\|^2$ 与两个投影正交，(2) 的上端为
$$
 V+\frac{\|E\|^2}{c-1}+
 \Phi+ 2\sqrt{o_2}\,r_*+c z_*^2,\qquad
 \Phi=-2\langle\alpha,w\rangle+c\|w\|^2+2\langle G,d\rangle,
 \quad G=M^*OU . \tag{3}
$$
取 $0<y<1,\ \lambda>0,\ h=1-cy/2>0,\ L=P+\lambda h$。给 $\Phi$ 加上由 (1) 得到的非负量
$$
 (2\lambda/y)[y\langle\alpha,d\rangle-\langle d,(P+\lambda)d\rangle].
$$
常数项为 $-2yh\|\alpha\|^2$，线性项为 $2\langle2\lambda h\alpha+G,d\rangle$，二次项为 $-(2\lambda/y)\langle d,Ld\rangle$。在全部 d 上配方，再对交叉项用正数 t 的 Young 不等式，
$$
\begin{aligned}
 \Phi&\le -2yh\langle\alpha,P L^{-1}\alpha\rangle
 +2yh\langle \alpha,L^{-1}G\rangle
 +\tfrac{y}{2\lambda}\langle G,L^{-1}G\rangle\\
 &\le yh\langle\alpha,(t-2P)L^{-1}\alpha\rangle
 +\left(\tfrac{yh}t+\tfrac{y}{2\lambda}\right)
 \frac{M_4^2 U_{O,4}^2}{1+\lambda h}. \tag{4}
\end{aligned}
$$
这里 $M_4$ 是[算子四范](../sensor_row/PROOF.md)上端，$U_{O,4}$ 是下节的可见流四范。$L$ 在隐藏空间上正定。未将 d 当成与 X 独立的扰动。

写 $p_k=1+.5127k$，$f_k$ 在 $k=9,18,45$ 分别为 $1/3,1/6,1/12$，其余为零。由群平均，(4) 第一项的各壳权为 $y h(1-f_k)(t-2p_k)/(p_k+\lambda h)$。有两种使用方式。

1. **绝对率。** 取 $(c,y,\lambda,t)=(2,1/2,156,17/2)$，故 $h=1/2$。式 (3) 前两项相加为 $\mu\|U\|^2$。将 1 加在上述各壳权上，按 [vis_flow 的真实生成元试验](../vis_flow/PROOF.md)对总多项式一次定价，[weighted.json](weighted.json) 上端为 1.103603799276727。再加 (4) 末项和 (3) 末两项即得表中第一列。
2. **实际差额。** 取 $\lambda=120,\ t=9$，A 用 $y=.014$，B 用 $y=.021$，$c=1/y$，仍有 $h=1/2$。保留 V，将式 (3) 的第二项用 $\tau^2 y/(1-y)$ 控制。对壳权
$$
 (1-f_k)(9-2p_k)/(2p_k+120)
$$
作同一个真实生成元试验，[gap.json](gap.json) 上端为 $-.14309056335814116523$。此处是有符号上端，需再乘 y。式 (4) 末项为 $y(1/9+1/120)M_4^2U_{O,4}^2/122$。与 $2\sqrt{o_2}r_*+z_*^2/y$、得分项相加仍为负，得表中第二列。以此差额下端 $\Delta$ 除以 $V_{\max}$ 给信息损失比例下端，因为 $0<V\le V_{\max}$。

## 3　可见二次流四范

使用[同一 Stein 耦合及有序核](../feedback_op/PROOF.md)，写 $X=.824e_0+Z+W$，Z 为完整中心高斯场，$q_i=2.974+K_i$。记二次核为 $u(i,j)$，球外取零。可见输出 k 的三项是
$$
 \sum_{i+j=k}u(i,j) Z_i Z_j,\qquad
 2\sum_{i+j=k}u(i,j) W_i Z_j,\qquad
 \sum_{i+j=k}u(i,j) W_i W_j .
$$
输出非零，无常数缩并。[moments.py](moments.py) 分别付四范，最后 Minkowski。

* **高斯项。** 对输出平方模之和作 Wick 排序。常数项 $a=\sum_{k\in O,i+j=k}2u(i,j)^2/(q_iq_j)$，二次项系数 $b_i=\sum_{j:i+j\in O}4u(i,j)^2/(q_iq_j)$。将每个 $(i,j,-r,-s)$、$i+j=r+s=k\in O$ 的有序系数 $u(i,j)u(r,s)$ 按多重集 l 合并为 $d_l$。总四次矩为
$$
 a^2+2\sum_i b_i^2+
 \sum_l d_l^2\frac{\prod_i m_i(l)!}{\prod_{i\in l}q_i}.
$$
* **线性项。** 置 $D_i=.02+\underline{K_i^{1/3}}$，向下取有理近似。矩阵 $Y_{ki}=2u(i,k-i) Z_{k-i}/\sqrt{D_i}$，只用可见输出行。逐元方差 $s_{ki}=4u(i,k-i)^2/(D_i q_{k-i})$，球外为零。令 A、B 分别为最大行和、最大列和。对固定可见单位实向量 p，$Y^*p$ 是实高斯向量，协方差迹至多 A，最大特征值至多 B。后者因任一单位输入 x 的方差按高斯动量 j 分组，上界为
$$
 \sum_j\left|\sum_{k\in O}\bar p_k x_{k-j}
     \frac{2u(k-j,j)}{\sqrt{D_{k-j}q_j}}\right|^2
 \le \sum_{k,i}|x_i|^2 s_{ki}\le B .
$$
正负 Fourier 共轭对应实高斯的正交变换。用高斯分部，协方差迹和最大特征值给 $\mathbb E\|Y^*p\|^{2m}\le\prod_{j=0}^{m-1}(A+2jB)$。固定 Y 后在可见实六维单位球面平均，保留最大奇异值的左向量分量，得到
$$
 \mathbb E\|Y\|_{\rm op}^{2m}\le
 \prod_{j=0}^{m-1}(A+2jB)(6+2j)/(1+2j).
$$
对 $r=2m\ge12$，位移 $\|D^{1/2}W\|$ 使用 [dir_moment](../feedback_op/linear.py) 的四、六阶上端，按 $\theta=1-12/r$ 和 $1-\theta$ 插值，因 $1/r+\theta/4+(1-\theta)/6=1/4$。这一步不假设位移与高斯独立。
* **二次项。** 非零输入置 $z_i=K_i^{1/8}W_i$。逐输出用 Cauchy，模长不超过 $\max_{i+j=k,i,j\ne0}|u(i,j)|/(K_iK_j)^{1/8}$ 乘 $\sum|z_i|^2$。后者的四次矩至多 $\mu_{\rm coupling}\|W_\perp\|^6\|\nabla W\|^2$。零输入项另用 $2\max_{k\in O}|u(0,k)|\,\||W_0|\|W_\perp\|\|_4$。

据此 A 和 B 的 $U_{O,4}$ 上端分别为 .9602104858961 和 .9632824485384。

## 4　原五帧与复算

短时使用 $\lambda=0$，按[原有符号壳交叉价格](../vis_flow/PROOF.md)取固定参数 $.15$，原式直接给 $L(y)\ge\mu\|v-yHU\|^2$。对 $g'=y-g$ 按 128 格使用 [params.json](params.json) 的分段常值 y。令 $\delta=.016/128$，格首上端 u，格内对 $0\le s\le\delta$ 用 $u+s(y-u)_+$，下格起点用
$$
 (1-\delta+\delta^2/2)u+(\delta-\delta^2/2+\delta^3/6)y.
$$
这是 $e^{-\delta}$ 和 $1-e^{-\delta}$ 的分别上端，非负项逐次上舍入。用 $z(g)=Ag+B_2g^2+B_3g^3$，积分 $L(y)+2\sqrt{\mu\|Ov\|^2}\,z(g)+z(g)^2$。仿射上端从 u 到 w 时，j 次幂的格均值为 $\sum_{i=0}^j u^iw^{j-i}/(j+1)$。控制分格不离散化扩散。

在仓库根运行以下命令，各上端按有理数和整数幂核对。浮点提议仅用于选取试验控制，证书只读取保存的有理参数。

~~~powershell
python -B -X utf8 goal03_dynamic/strong_control/verify.py
python -B -X utf8 goal03_dynamic/strong_control/check.py --propose
~~~

本页使用既有上游静态证书和数值保护，未增加统计事件、物理轨迹或确认集访问。完整路径与任意观察长度的结论仅针对原连续稳态盒。未给出非稳态制备、原时间步误差或多尺度指数的替代验证。
