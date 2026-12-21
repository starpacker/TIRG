# 直接反向漂移二范的六次消元及定量障碍

在原三维有限盒的连续稳态中，反向标记可以直接按高斯二范计价，但本页标量证书的上界 777.647 远高于试算目标 5。固定第一步和末端的全场放缩后，改变四次乘子的平移参数也不能使证书达到 5。这个下限约束一类估计方法，不能据此推断真实反向漂移大或相机没有信号。

## 一　原量与四次形式的局限

沿用[稳态尾性](../density_form/PROOF.md)和[补偿形式](../density_compensate/REPORT.md)。空间平均记作 $\int$，$K=-\Delta_s,\ G=|\nabla_s X|^2$，$\Pi$ 是原 123 维实 Fourier 投影，球内物理频率至多 9。$m_0=2.974,\ \beta=.824,\ \varepsilon=.02,\ Q=K+m_0$。比较高斯为 $\gamma=N(\beta e_0,Q^{-1})$，真实密度为 $r=d\mu/d\gamma$。令
\[
 B=-(1+K)X+\Pi(\varepsilon G-X^3/6),\qquad
 D=B+Q(X-\beta e_0),\qquad
 L=\Delta+B\cdot\nabla,\quad V=\delta_\gamma D/2 .
\]
$\nabla,\Delta$ 为场坐标的梯度和 Laplace 算子。反向漂移相对同一 OU 的差为 $D^-=2\nabla\log r-D$。拟估计
\[
 J=\sum_{K_i\in\{9,18,45\}}\xi_i\gamma |rD_i^-|^2,\qquad
 \xi_i=4K_i/(m_0+K_i)^2 .
\]
仅有 $\gamma r^2,\gamma|\nabla r|^2$ 与四次势矩的上界一般不足以估计这个量。举例，在单个 $K=9$ 的归一实余弦方向 y 上，令
$h_t=\exp(qty/2-qt^2/4)$，$q=9+m_0$。则 $h_t^2\gamma$ 在 y 上平移 t，$\gamma h_t=e^{-qt^2/8}$。令 $r_t=(1+t^{-5/2}h_t)/(1+t^{-5/2}\gamma h_t)$。其密度方差、梯度能量都趋于零，所有四次以下及四次的加权二矩均趋于原高斯值，而用 $2\nabla r_t-Dr_t$ 计算 J，会出现 $t$ 量级的正项。原因是 $D_y$ 沿 y 的三次系数为 $-\int e_y^4/6\ne0$，梯度只产生一次 t，交叉项指数衰减。这个例子没有满足真实稳态方程。为排除这种远尾，需要比前述上界更强的输入。

## 二　带权稳态恒等式

写 $\mathcal E(f)=\gamma|\nabla f|^2$。由 $\gamma r Lr=0$，
$\gamma r D\cdot\nabla r=\gamma Vr^2=\mathcal E(r)$，因此
\[
 \gamma|rD^-|^2=\gamma r^2|D|^2,\qquad
 J\le\xi_*\gamma r^2|D|^2,\quad\xi_*=\frac{36}{(9+m_0)^2}.                      \tag{1}
\]
第一式只对全场总和成立，不能逐壳应用。

对正光滑乘子 M，以 $Mr$ 作稳态测试，高斯分部得到
\[
 \mathcal E(\sqrt M\,r)-\gamma V M r^2
       =\gamma r^2(LM/2+|\nabla\sqrt M|^2).                                   \tag{2}
\]
具体地，展开 $\gamma(\nabla r-Dr)\cdot\nabla(M r)=0$，含 $\nabla M$ 的交叉项和分部产生的迹合成 $-LM/2$。下文 M 有正下界且至多四次，可用原有限盒的四次指数尾和密度内部估计先截断再去截断，无额外初态假设。

选任意实数 a，记
\[
 M=\int (X^2-a)^2+24,\qquad Z=\Pi(X^3-aX),\quad
 F=\int X^4,\quad s=\int X^2,\quad A=\int G,\quad H=\int X^2G .
\]
有 $\nabla M=4Z$ 和 $|\nabla\sqrt M|^2=4\|Z\|^2/M\le\|Z\|^2/6$。场迹使用 $\sum_i e_i(x)^2=123$，空间分部使用 $\int X^3 KX=3H$，故
\[
 LM/2=738s-246a-6H+2aA-(2+a/3)(F-as)-\|Z\|^2/3+.04\langle Z,G\rangle .
\]
这里 $\|Z\|$ 指场空间范数，$\langle Z,G\rangle=\int ZG$。第一组样条证实
$\gamma V f^2\le .995\mathcal E(f)+ b\gamma f^2,\ b=29$。
应用于 $\sqrt M\,r$，舍去非负的 .005 倍能量，得
\[
 \gamma r^2\!\left(\frac{\|Z\|^2}{36}-\frac{.04}6\langle Z,G\rangle\right)
 \le \frac16\gamma r^2[bM+738s-246a-6H+2aA-(2+a/3)(F-as)].                     \tag{3}
\]
由 $d(x)=(m_0-1-a/6)x-m_0\beta$，恰有 $D=d(X)-Z/6+.02\Pi G$。式 (3) 左侧正是平方中的六次项和主动交叉项。该选择保留了交叉符号。

还需 $\int G^2\le405H$。对空间单位方向 u，$f=\partial_u X$，有 $\|\partial_u^2 f\|_4\le81\|f\|_4$。可直接将 $v^2=1/3+4\sum_{j\ge1}(-1)^j\cos(j\pi v)/(j\pi)^2$ 用于每个 $v=k\cdot u/9$，$|v|\le1$。余弦算子为两平移的平均，系数绝对和为 1。于是
\[
 \int f^2(\partial_u f)^2=-\tfrac13\int f^3\partial_u^2 f\le27\int f^4,\qquad
 \int f^4=-3\int X f^2\partial_u f\le3\sqrt{27\int X^2 f^2\int f^4}.
\]
故 $\int f^4\le243\int X^2 f^2$。三维单位球平均给 $G^2/5$ 和 $G/3$，即得所需常数。

用 $\|\Pi G\|^2\le\int G^2$，合并式 (3) 后只需四次势
\[
\begin{aligned}
 \gamma r^2|D|^2&\le\gamma r^2 P_a,\qquad P_a=\int[p(X)+u(X)G],\\
 p(x)&=\frac{b((x^2-a)^2+24)+738x^2-246a-(2+a/3)x^2(x^2-a)}6
 +d(x)^2-(x^3-ax)d(x)/3,\\
 u(x)&=a/3-.838x^2+.04d(x).
\end{aligned}
\]
其中 $.838=1-405(.02)^2$。

## 三　数值证书与这条路线的必要费用

取 $a=14,\ t=1/50$。第二组样条证实
\[
 \gamma(V+tP_a) f^2\le .995\mathcal E(f)+b_2\gamma f^2,\qquad
 b_2\le10491.714814024000134/200 .
\]
代入 $f=r$，由[原密度方差](../density_mark_center/mass_checked.json)得
$\gamma r^2\le1.1807880010842570$。舍去非负能量后
$\gamma |rD^-|^2\le3097.122740799372$，$J\le777.646837542652$。

对任何实 a 和正 t，只要第二步仍使用全体 f 的这种形式并按 $J\le\xi_* b_2(\gamma r^2)/t$ 结账，就有必要条件
\[
 \xi_* b_2(\gamma r^2)/t\ge\xi_*\gamma P_a\ge84.33266672 .
\]
第一步将常数 1 代入第二组不等式，使用 $\gamma V=0$ 和 $\gamma r^2\ge1$。第二步固定 $b=29$ 和 M 中的 24，用单点高斯均值 $\beta$、方差 $\sum q_i^{-1}$ 以及 $\gamma G=123-m_0\sum q_i^{-1}$。空间单点下 X 与其梯度独立，所以 $\gamma P_a$ 为可精确计算的二次函数，正二次系数，直接取顶点下端。该障碍不适用于保留三壳方向、四阶密度中心或进一步使用真实稳态约束的其它方法。它也不改变 [已有的混合范数界](../density_mark_center/PROOF.md)。

## 四　保留方向的一条恒等式

定义 $p_{\rm phys}=d\mu/dX$，$s_p=\nabla\log p_{\rm phys}$，$U$ 为原显式二次流，$C=D-U$，$F_0=B-U$，$T=F_0-s_p$，$W=rT$。$F_0$ 为梯度，$\delta_\gamma U=0$。令 $L^-=\Delta+(2s_p-B)\cdot\nabla$。微分真实稳态方程
$\Delta\log p_{\rm phys}+|s_p|^2-B\cdot s_p-\operatorname{div}B=0$，得
$L^-s_p=(JB)^\top s_p+\nabla\operatorname{div}B$，雅可比的行是输出方向。减去此式并用 $JF_0=(JF_0)^\top$，得到
\[
 L_\gamma^* W=r L^-T=
 (-JB+JU+(JU)^\top) W-r\nabla(U\cdot C).
\]
这里 $\operatorname{div}U+U\cdot F_0=U\cdot C$。又有
$rD^-=\nabla r-rU-W$，$\gamma|W|^2=\gamma r^2|C|^2-\mathcal E(r)$。由[三壳证书](../density_mark_center/camera_checked.json)和三角不等式，若能证 $\gamma|W|^2\le3.3$，即可将 J 上端压至 5 内。当前没有该向量方程的相应估计。

## 五　复算

在仓库根执行下式。只依赖原场形式代码、已存样条和密度方差回执。没有新数据、确认访问或新轨迹。

~~~powershell
python -B -X utf8 goal03_dynamic/density_reverse_mass/check.py
~~~

[程序](check.py) 调用[原有理场核验](../density_compensate/field.py)。第二组在原标量基项和梯度项分别加 $2tp,2tu$ 的 Bernstein 系数，两端半轴与内部格点一起验算。两组各 220 段，1100 个四次控制点，开方下取整。原程序给出的 I 量为 $b_i/(1-\eta)$，因此要除 200。核验不使用 [浮点提议器](pilot.py)。[回执](checked.json) 的下限分数为准。该上界不够替代原历史定价，未给出完整符号、相机 KL、物理初态或时间步判决。
