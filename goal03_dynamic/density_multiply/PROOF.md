# 按频率分配真实密度的梯度能量

原三维连续主动稳态满足
\[
 \boxed{\quad \sum_i \xi_i \|\partial_i r\|_{2,\gamma}^2
       \le 28.045672238196461,\qquad
       \xi_i=\frac{4K_i}{(K_i+2.974)^2} .\quad}                     \tag{1}
\]
这是三维实场全部非零模共同满足的一条约束。它控制正向传播中需要的密度导数，
避免把总梯度能量都分配给少数低频模。这里 \(r=d\mu/d\gamma\) 是真实稳态
相对于原比较高斯的密度，\(\|\cdot\|_2\) 均在 \(\gamma\) 下计算。
在 \(R=133,C=1.02\) 的[低频谱证书](../density_band/REPORT.md)下，
[有理核验](checked.json)给出以下向外取整的单模上端。

|壳 K|实维数|只用总能量的导数|用 (1) 的导数|场乘子 \(\|Y_i r\|_2\)|移位导数 \(\|(\partial_i-q_iY_i/2)r\|_2\)|
|---:|---:|---:|---:|---:|---:|
|9|6|9.507|4.315|1.106|5.776|
|18|12|6.723|3.779|.706|7.157|
|45|24|4.754|3.866|.417|9.527|

若另证 \(Z\le1.02+\mathcal E/144\)，用同一十个试向量重新计算，
(1) 的右端减到 \(11.072684738381068\)。回执将此条件结果单列为 if144。
本目录不承担 144 谱消元的验证。

## 1　移频时同时改变各方向的 Young 系数

用 [density_gauge](../density_gauge/PROOF.md) 的物理漂移 D、主动二次场、
区间和尾部记号，\(m=2.974,\ q_i=m+K_i,\ Y=X-.824 e_0,\ V=\delta_\gamma D/2\)，
\(G=|\nabla_{\rm space}X|^2\)。记原证明中用于构造试向量的移频常数为
\(\kappa\)，令 \(r_0=m+\kappa,\ \lambda=1.36522958\)。
对各壳常数 \(0<t_i\le1\)，取
\[
 \lambda_i=\lambda t_i^2,\qquad \delta_i=\lambda-\lambda_i,\qquad
 \kappa_i=(q_i+\kappa)/t_i-q_i,\qquad
 A_i=t_i F_i-\lambda_i\kappa_i Y_i/2 ,
\]
其中 F 按原证明第 2 节构成，仍用 \(r_0\) 作分母的常数项。
记 \(E_i(f)=\|\partial_i f\|_2^2\)。分部和逐方向 Young 给
\[
 2\gamma[Vf^2]\le \sum_i\lambda_i E_i(f)
   +\gamma\left[f^2\left(\delta_\gamma(D-A)+\sum_i A_i^2/\lambda_i\right)\right].
\]
展开后 \(\sum_i |t_i F_i|^2/\lambda_i=\|F\|^2/\lambda\)，
且混合项把负散度中 \(q_i t_i Y_i F_i\) 的系数改为 \(q_i+\kappa\)，
与原来相同。因此主动项的符号抵消和原证明 (3)、(4) 的壳上平方和控制全部保留。
在实三角基下，基底平方和为常数，含一次空间梯度的混合迹为零，主动二次场
乘任意壳乘子仍为零迹。负散度中的迹只需用
\[
 S=\sum_i\frac{t_i}{K_i+r_0},\qquad
 T=\sum_i\frac{t_i K_i}{K_i+r_0}
\]
替代原来的 S、T。移频产生的剩余标量为
\[
 \sum_i\left\{\frac{\lambda_i\kappa_i(2q_i+\kappa_i)}4Y_i^2
              -\frac{\lambda_i\kappa_i}2\right\}.
\]
相对原标量的精确改变量是
\[
 \frac14\sum_i\delta_i q_i^2 Y_i^2+
 \frac\lambda2\sum_i[\kappa-t_i(K_i+r_0-t_iq_i)].               \tag{2}
\]
取 \(\delta_i\) 接近 \(w\xi_i\) 时，(2) 的第一项恰可由 \(w\int G\) 上包。
这是选择 \(\xi_i\) 的原因。

[shell_verify.py](shell_verify.py) 取 \(\rho=1-10^{-17}\)，对每个目标值 \(d_i\) 用
\(t_i=\sqrt{1-d_i/\lambda}\) 的有理上包，零目标取 1，逐壳检查
\(\rho d_i\le\delta_i\le d_i\)。把 (2) 的常数加到原 \(C_0\)，用新 S、T，
在下述第一种情形另把 w 加到原 \(V_0\)。其余区间 Bernstein 检验、两边半轴的
普通幂系数检验及分段原函数的弱导数与上游相同。记由此得到的上端为 B，
它对应 \(2V\) 的势能常数，未除以 \(2-\lambda\)。

* low 和 high 取 \(d_i=w\xi_i\)，分别用 \(w=.4,.9\)。令 \(N(f)=\sum_i \xi_i E_i(f)\)，
  \(B_*=B\)。
* a、d、c 各选一个壳 S，依次为 \(K=9,18,45\)，壳内目标为常数
  \(d_i=w=\lambda\cdot{\tt coef}\)，壳外为零。此时 (2) 的第一项留在公式中，
  不添加局部 \(G\) 项。记 \(q=K+m,\ n=|S|\)，取 \(B_*=B+wqn/2\) 和
  \[
    N(f)=\sum_{i\in S}\|(\partial_i-qY_i/2)f\|_2^2
    =\sum_{i\in S}\left(E_i(f)+q\gamma f^2/2-q^2\gamma[Y_i^2f^2]/4\right).
  \]
  等号由高斯分部得到。用 \(\delta_i\ge\rho w\) 时作用于非负的整个平方。

记 [density_resolve](../density_resolve/PROOF.md) 的常数和形式为
\(\eta=\lambda/2,\ b=(1-\eta)I_*,\ Q(f,f)=b\gamma f^2+\eta\sum_i E_i(f)-\gamma[Vf^2]\)。
两种情形均已证明
\[
 \frac{\rho w}2 N(f)\le Q(f,f)+\Delta\gamma f^2,\qquad
 \Delta=B_*/2-b .                                                \tag{3}
\]

## 2　对同一真实稳态消去常数方向

取前述 density_resolve 的 \(g=1+u,\psi,P,a,p,d\) 及同一十方向的有理系数。
故 \(Q(r,g)=\mu P\)，\(a=\gamma P\)，\(p^2=\operatorname{Var}_\gamma P\)，
\(d=Q(g,g)\)。另算 \(U_0=\gamma u^2,\ U_1=\gamma(Pu),\ U_g=\sum_i E_i(u)\)。
令 \(\mathcal E=\sum_i E_i(r), Z=\gamma r^2\)，
\(s^2=C-1+\mathcal E/R\ge Z-1,\ \ell=1-\eta-b/R\)。
在 (3) 中代入 \(f=r-\alpha g,\ \alpha\ge0\)。
保留混合项 \(\mu(P+\Delta g)\)，其下端为
\(a+\Delta-s p_\Delta\)，其中
\(p_\Delta^2=p^2+2\Delta U_1+\Delta^2 U_0\)。由 \(\Delta>0\) 和稳态平方恒等式得
\[
 \begin{aligned}
 \frac{\rho w}2 N(r-\alpha g)
 &\le b+(1-\eta)R(C-1)-2\alpha a+\alpha^2 d\\
 &\quad+\Delta[(1-\alpha)^2+\alpha^2 U_0]
 +2\alpha p_\Delta s+(\Delta-\ell R)s^2 .                    \tag{4}
 \end{aligned}
\]
[price.py](price.py) 用 density_resolve (1) 重新计算 s 的上端，
再在零到该上端之间精确最大化 (4) 的二次多项式，记所得上端为 M。
取 \(N(r)\le(\sqrt{2M/(\rho w)}+\alpha\sqrt{N(g)})^2\)。
第一种情形取 \(N(g)\le \max_i\xi_i\,U_g\)。
第二种情形用 \(\gamma[(\sum_S Y_i^2) g^2]\ge(n-2\sqrt{2nU_0})/q\)，
因为 \(g=1+u,\gamma u=0\) 且该壳平方和方差为 \(2n/q^2\)。
由此 \(N(g)\le U_g+qn(1+U_0)/2-q(n-2\sqrt{2nU_0})/4\)。
在百分格上枚举 \(\alpha\) 只改变严格不等式的选择。

## 3　给时间核的接口和复算

三壳各自都是一个有符号轴置换轨道，平移使正弦与余弦等价。
采用复模式 \(X_i=(x_c+\mathrm i x_s)/\sqrt2\) 时，
平方范数是两个实坐标平方范数的平均，对导数也成立。
因此每个单模取该壳二范平方上端除以实维数 n。
若单模导数上端为 A，高斯分部给 \(q\|Y_i r\|_2^2\le Z+2A\|Y_i r\|_2\)，
解正根即可得到表中第三项价格。对目标三壳非负核费 \(c_j\)，
若原价格写成 \(\sum_j c_j\|\partial_j r\|_2\)，可直接用
\[
 \sqrt{N(r)\sum_j c_j^2/(n_j\xi_j)}
\]
支付，其中 N 取第一种情形。这比逐个代入单模上端保留了更多约束。

~~~powershell
python -B -X utf8 goal03_dynamic/density_multiply/price.py
~~~

主程序重算五份分段控制的有理包围并比对回执。offer.py 可浮点重提候选，
主核验不依赖浮点求解。默认不写盘，只有 --write 允许创建新文件且拒绝覆盖。
没有新轨迹、抽样或步长近似。此处只处理原连续稳态，不推断离散初始律或完整 A 的符号。
