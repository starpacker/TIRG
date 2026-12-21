# 原三维连续稳态的相对密度得分

在固定主动盒中，用相对密度平方作权，得到真实稳态相对高斯的得分二阶矩

$$
 \boxed{\quad I=\frac{\int |\nabla\rho|^2\,d\gamma}{\int \rho^2\,d\gamma}
       \ \le\ 127.594439232931036 .\quad}
$$

这里 $\rho=d\mu/d\gamma$，$\mu$ 是原连续主动稳态，$\gamma=N(.824 e_0,(K+2.974 I_d)^{-1})$，$I_d$ 是恒等阵。此 I 与相机 KL 有别。若 $Z=\gamma\rho^2$ 且 $J=\gamma|\nabla\rho|^2$，本式给 $J\le127.594439232931036 Z$。与 $Z\le c+J/R$ 合并要求 R 大于本上端。没有在这里把 J 或相机读数的符号当成已证。计算不使用轨迹、步长近似、辅助抽样或确认数据。

## 1　稳态等式与频率平移

场空间为 123 维实欧氏空间，$\nabla,\operatorname{div}$ 是场空间算子，$D_s$ 是物理空间梯度，$K=D_s^*D_s$ 的符号为 $9|i|^2$，$\Pi$ 为原半径 3 的投影。空间积分归一。设
$$
 m=2.974,\quad \beta=.824,\quad e=.02,\quad Y=X-\beta e_0,\quad
 G=|D_s X|^2,\quad d(x)=(m-1)x-m\beta-x^3/6 .
$$
物理漂移为 $B_{\rm phys}=-(1+K)X+\Pi(eG-X^3/6)$，故 $D=B_{\rm phys}+(K+m)Y=\Pi[d(X)+eG]$。记
$$
 \delta_r F=\langle(K+r)Y,F\rangle-\operatorname{div}F,\qquad
 d\nu=\rho^2 d\gamma/Z .
$$
沿用[真实稳态尾性](../density_form/PROOF.md)第一节。由四次 Lyapunov 函数和缩小球上的椭圆内部估计，$\rho,\nabla\rho$ 乘任意多项式仍在 $L^2(\gamma)$。以下测试可先乘光滑紧支截断，再去掉截断。取稳态方程的测试函数为 $\rho$，高斯分部即
$$
 \gamma|\nabla\rho|^2=\gamma[\rho D\cdot\nabla\rho]
 =\tfrac12\gamma[\rho^2\delta_m D].
$$
任意试向量 A 满足 $\nu\delta_m A=2\nu[A\cdot\nabla\log\rho]$。对 $0<\lambda<2$ 作 Young 不等式，令 $r=m+\kappa>0,\ A=F-\lambda\kappa Y/2$，得到
$$
 \begin{aligned}
 (2-\lambda)I
 &\le\nu[\delta_m(D-A)+\lambda^{-1}\|A\|^2]\\
 &=\nu\!\left[\delta_m D-\delta_r F+
   \frac{\|F\|^2}{\lambda}
   +\frac{\lambda\kappa}2\delta_m Y+\frac{\lambda\kappa^2}4\|Y\|^2\right]. \tag{1}
 \end{aligned}
$$
这里 $\delta_m Y=\int(m(X-\beta)^2+G)-123$。平方展开的混合项是 $-\kappa Y\cdot F$，最后一项为正。改变 r 只是在同一物理方程上选取测试函数。

## 2　主动项和分部的边界

采用[主动项平方和](../density_sos/PROOF.md)的同一实二次向量 $A_2$。所需的三个性质为
$$
 \int(KX) A_2=\int(KX)G,\qquad
 \operatorname{div}(p(K)A_2)=0,\qquad
 \|A_2\|^2\le33\int (X-z)^2G .
$$
其中 z 可取任意常数，$p(K)$ 为任意实频率乘子。取实标量函数 $a,B,\phi$，设
$$
 F=(K+r)^{-1}\Pi\!\left[r a(X)+K(B(X)+e A_2)
                      +D_s^*(D_s X\,\phi(X))\right].
$$
写 $S=\sum_i(K_i+r)^{-1},\ T=\sum_i K_i/(K_i+r)=123-rS$。直接分部得到
$$
 \begin{aligned}
 \delta_r F
  &= \int \{r[(X-\beta)a(X)-S a'(X)]
                     +(G-T)(B'(X)+\phi(X))\}
                  +e\int(KX)G,\\
 \delta_m D&=\int\{m(X-\beta)d(X)+(G-123)d'(X)+em(X-\beta)G\}
                  +e\int(KX)G. \tag{2}
 \end{aligned}
$$
后一式的主动场迹为零，因为零频梯度为零，非零频按相反波矢配对。两个 $e\int(KX)G$ 的符号相同，故在 (1) 中抵消。剩下的 $em(X-\beta)G$ 全部保留。

**分段函数。** 本证书用连续分段二次函数 a、B。在各开段取它们的普通导数。$\phi$ 有界且分段连续，在段界可跳跃。令 $P(x)=\int_0^x\phi(s)\,ds$。则 $P$ 全局 Lipschitz，$D_s^*(D_sX\,\phi(X))=K P(X)$ 取空间弱导数，投影后按各 Fourier 系数乘 K 即可。对场变量求弱导数时只有 $P'=\phi$，不需要对 $\phi$ 求导。用实标准正交基 $e_i$ 表示，迹为 $\int\phi(X)\sum_i K_i e_i^2/(K_i+r)=T\int\phi(X)$，内积为 $\int G\phi(X)$，因此负散度中系数恰为 $G-T$。

也可先将 $\phi$ 在实线上卷积光滑化。对平滑试向量直接求迹，含 $\phi'$ 的因子是
$\sum_i e_i D_s e_i/(K_i+r)=\tfrac12 D_s\sum_i e_i^2/(K_i+r)=0$。
这在每个空间点成立，故跳边处也没有额外测度。对每一固定空间点，场值取有限个结点的事件是实场空间零测集。由 Fubini 和前述多项式尾界，可以按有界逼近去光滑化。a、B 在每个结点两侧取值一致，也没有跳跃的奇异导数。

## 3　各壳的联合二次型

令 $b,L,\eta>0$ 和 c 为有理参数，取正定阵
$$
 N=\begin{pmatrix}\eta&c\\c&1/b\end{pmatrix},\qquad M=N^{-1}.
$$
取 $D_*>0$ 使每个壳 $k=K_i$ 满足
$$
 \eta r^2+2crk+k^2(1/b+1/L)+k/D_*\le(r+k)^2 .\tag{3}
$$
零壳只需 $\eta\le1$。非零壳把 F 的四个输入写成 $a_i,B_i,e(A_2)_i,(D_s^*(D_s X\,\phi))_i$，行向量系数为 $(r,k,k,1)/(r+k)$。以 $\operatorname{diag}(M,L,D_*/k)$ 为二次型的 Cauchy 正好给 (3)。梯度的伴随项满足 $\sum_{i\ne0}|(D_s^* H)_i|^2/K_i\le\int|H|^2$。其余块用 Parseval，正定的常矩阵 M 允许在舍弃投影时保留 a、B 的交叉。于是
$$
 \|F\|^2\le\int\{(a,B)M(a,B)^\top +33Le^2(X-z)^2G+D_* G\phi^2\}. \tag{4}
$$

## 4　每一格与全部尾部

将 (2)、(4) 代入 (1)。写 $y=x-\beta,\ W=D_*/\lambda$，定义
$$
 \begin{aligned}
 C_0(x)&=m y d(x)-123d'(x)+\tfrac{\lambda\kappa}2(my^2-123)
                  +\tfrac{\lambda\kappa^2}4 y^2,\\
 V_0(x)&=d'(x)+em y+\lambda\kappa/2+
                            33 Le^2(x-z)^2/\lambda,\\
 U(x)&=C_0(x)-r y a(x)+r S a'(x)+T B'(x)
                 +(a(x),B(x))M(a(x),B(x))^\top/\lambda,\\
 v(x)&=V_0(x)-B'(x).
 \end{aligned}
$$
剩余被积函数为 $U+T\phi+G(v-\phi+W\phi^2)$。在 $[-15,15]$ 各个开段上，若 $1-4Wv>0$，取
$$
 \phi(x)=\Phi(v(x)),\qquad \Phi(t)=\frac{1-\sqrt{1-4Wt}}{2W}.
$$
故 G 的系数恰为零。平方根在每格上都检查过离零的距离。

每格以局部坐标 $s\in[0,1]$ 写 $u=(a,B)=\sum_{j=0}^2 p_{2j}(s)u_j$，$p_{nj}={n\choose j}s^j(1-s)^{n-j}$。输入数组第 $2i,2i+1,2i+2$ 项除以公共整数刻度即第 i 格的三个控制点，相邻格共享端点。由 $M\succ0$ 得
$$
 \sum_jp_{2j}\,u_j M u_j^\top-u M u^\top
    =\sum_j p_{2j}(u_j-u)M(u_j-u)^\top\ge0 .
$$
因此只在 U 中用控制点的二次型的加权和替换实际平方，得到 $\widetilde U\ge U$。其他多项式按原式取精确系数。将 $\widetilde U$ 与 v 升到四次 Bernstein 基，系数分别为 $U_j$ 与 $v_j$。在 $1-4Wt>0$ 上 $\Phi''(t)=2W(1-4Wt)^{-3/2}>0$，所以
$$
 U+T\Phi(v)\le \sum_{j=0}^4 p_{4j}\,[U_j+T\Phi(v_j)] .
$$
逐个确认 $1-4Wv_j>0$ 且 $U_j+T\Phi(v_j)\le(2-\lambda)I_*$ 即覆盖全格。这里没有用格点抽样代替区间控制。

两个外侧半轴上置 $a=B=\phi=0$。内层 a、B 的两个最外侧端值都为零。将 $x=\pm(15+t)$ 代入 $C_0,V_0$，$t\ge0$，分别检查所有普通幂系数非正，常数项负。因此两侧尾部的整个贡献非正。

## 5　复算与适用范围

[第一份证书](first.json) 取 $c=0$，90 格，核验结果为 [145.586754530289706](initial.json)。[第二份证书](candidate.json) 取 $c=-.1558997$，240 格，1200 个 Bernstein 控制点全部通过。[结果](checked.json) 给出 $1-4Wv_j\ge.509888983957702$ 和 $I\le127.594439232931036$。

[check.py](check.py) 使用有理运算、整数平方根的向下取整和上端向上取整。另一实现 [audit.py](audit.py) 对 9 个壳直接检查全部 135 个主子式。用各格五个有理节点精确插值恢复四次多项式，再恢复 Bernstein 控制点。设 $q_j=((2-\lambda)I_*-U_j)/T$，条件 $\Phi(v_j)\le q_j$ 等价于 $2Wq_j\ge1$ 或 $v_j\le q_j-Wq_j^2$，因此第二实现不用开根。独立实现使用相同平方和常数、物理输入和候选，见 [audit.json](audit.json)。从仓库根运行

~~~powershell
python -B -X utf8 goal03_dynamic/density_gauge/check.py first
python -B -X utf8 goal03_dynamic/density_gauge/check.py
python -B -X utf8 goal03_dynamic/density_gauge/audit.py
~~~

可选 [propose.py](propose.py) 用对数障碍牛顿迭代建议控制点，读取 [参数](choice.json) 或使用 --first 的对照参数。[search.py](search.py) 在粗分格上选外部参数。优化器只产生候选，舍入后的数组由上述纯有理程序核验。该结果仅控制原连续稳态下的相对密度梯度，未涉及初态、离散化或多尺度验收。
