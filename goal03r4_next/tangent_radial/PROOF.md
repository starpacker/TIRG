# 用实际接受次数控制隐藏速度与径向矩

在原五帧窗口，继承的隐藏速度与当前场相关。先在每个波数上按已经接受的次数传播，再在一组随剩余片长缩短的线性函数上消去相同步数的被动漂移，可以保留这一相关性。下表是**速度二矩**的总体上包，接回电影还需真实门的矩阵支撑、源项、交叉项与两次比较核传输。它本身不是 KL、时间步误差或临界指数。

沿用 [切向传输](../tangent/PROOF.md) 与 [实际启动](../memory_response/TANGENT.md)，第 48 步重编号为 0，随后 16 步。$X_i$ 是原被动 MH 场，$\xi_i$ 是 123 维新高斯，$I_i$ 为接受指示，给定当前场的拒绝概率为 $r_i$。记 $Q=1-\Delta$，$q=1+9|k|^2$，$C(X)=\Pi X^3/6$，$h=.001,\ \sigma=\sqrt{2h}$。$H$ 是给定 A 或 B 相机的隐藏子空间，$V=1-H$。固定

$$
 D=1-h(Q+a),\qquad A_0=\tfrac h2Q^2[(1-hQ)^2-1],\qquad
 R_i=\langle A_0 X_i,b_i\rangle .
$$

这里 $A_0$ 始终沿用 [速度门](../velocity/PROOF.md) 的轴。$D$ 只用于切向速度。物理候选完整保留
$z_i=X_i-h(QX_i+C(X_i))+\sigma\xi_i=DX_i-h(C(X_i)-aX_i)+\sigma\xi_i$。

令 $b_i^\perp$ 为 $b_i$ 的全部非零频率。下表每列都是对 $i=0,\ldots,15$ 的期望之和。任意固定一台原相机都可用同一组上端。

|$a$|$\|b_i\|^2$|$\|b_i^\perp\|^2$|$\|A_0 b_i^\perp\|^2$|$(1-r_i)R_i^2$|$R_i^2$|
|---|---:|---:|---:|---:|---:|
|1.500|.004071410|.000210142|.0000034123|.00000140058|.00000683050|
|1.858|.004071410|.000209423|.0000034031|.00000129238|.00000634349|

[逐时与合计](diagonal.txt)。同一行内可以给各列加非负权。各行的 $b_i$ 不同，亦不同于原来按 $H J b_i$ 更新的速度，门价必须与该行的 $D$ 一致。

## 1　切向量的定义

$E_i,O_i$ 为从原 T4 两号权开始、含所有被拒提议的前缀指数似然的半和与半差，[源价格](../tangent_source/PROOF.md) 给其偶矩。这里两号各整部电影固定。令 $\theta_i=\sqrt{h/2}f(X_i)$，$f$ 包含固定 $g=.02$ 和 H(.55) 的原标量截帽。给定过去，写
$\theta_s=(V+sH)\theta_i$，$\gamma_s=\|\theta_s\|^2$，$B=.55/32$。则

$$
 \kappa_i=\int_0^1 e^{-\gamma_s/2}
  [O_i\cosh(\theta_s\cdot\xi_i)+E_i\sinh(\theta_s\cdot\xi_i)]ds,
 \quad u_i=c_i\sigma H\theta_i\kappa_i .
$$

$c_i$ 是给定当前场和过去后确定的标量，$0\le c_i\le1$，可以在少数场关闭整步源。不得对每个隐频任意给不同系数后继续套用第 5 节的三次抵消。用 [首帧仿射零模](../tangent/fiber.py) 的 $b_0$，非零频全为零。接受置 $b_{i+1}=D b_i+u_i$，拒绝仍为 $b_i$。

这个选择是切向等价变换。对 $J=1-h(Q+C'(X_i))$，门判据记为 $\mathcal D$，$\chi=1_{\mathcal D>0}$，继承速度的接受项变成

$$
 \xi_i\cdot(J-D)b_i/\sigma
    -\chi[\mathcal D_x b_i+\mathcal D_z D b_i].
$$

$(J-D)b_i/\sigma=-\sqrt{h/2}(C'(X_i)-a)b_i$，包括可见与隐藏高斯。不能把原先仅 $VJb_i/\sigma$ 的矩阵照搬。拒绝原子中继承项仍用全 $J$，由高斯分部直接消去 $D$。当 $c_i\ne1$，当前得分的源项中裸高斯部分改为 $(1-c_i)\lambda_i+c_i E_H\lambda_i$，门的位移仍用 $u_i$。本文件只定价后续传播。

## 2　按实际接受次数积累

对非零频 $k$，$d_k=1-h(q_k+a)$。令 $N_{j,i}$ 是 $j<\ell<i$ 中的接受数。沿任意历史，

$$
 b_{i,k}=\sum_{j<i} I_j d_k^{N_{j,i}} u_{j,k}.
$$

求和中实际入选的指数互不相同，从 0 开始连续。故对每个非负对角谱权 $w$，

$$
 \|b_i^\perp\|_w^2\le\sum_{j<i}\|u_j^\perp\|_{w\,L_i}^2,\qquad
 L_i(k)=\sum_{m=0}^{i-1}d_k^{2m}.                            \tag{1}
$$

这里 $\|v\|_w^2=\sum w_k|v_k|^2$。取期望给二矩，对两端取 $L^2$ 再用三角给四矩。不要求把 $I_j$ 当成独立样本。含零模的总速度另按 $D$ 收缩及 Minkowski 直接递推 $\|b_{i+1}\|_p\le\|b_i\|_p+\|u_i\|_p$。写向量随机变量的 $p$ 范数时，内部取欧氏范数。

## 3　被动场与前缀似然可相关

令 $\mathcal F_i$ 是提议前的历史，$\gamma=\|\theta_i\|^2$。由 Jensen 及高斯指数配对，

$$
 E[\kappa_i^2\mid\mathcal F_i]\le K_i=1.000148\,O_i^2+.01719\,E_i^2 .
$$

两个系数分别上包 $\cosh B,\sinh B$。四阶、八阶沿 [矩阵指数](../tangent_source/PROOF.md) 取固定 $B$ 下奇端行。因 $s$ 处只是把当前单步钟换为 $\gamma_s\le B$，所有偶次混合矩价格按非负系数单调上包。程序的 samples 返回 $E K_i,\|K_i\|_2,E\kappa_i^4,E\kappa_i^8$ 的上端。总源二矩以单步 $\gamma K_i$ 的 [charge](../tangent_source/price.py) 付，四矩用 $B^2 E\kappa_i^4$。

对非零谱权令 $f^*=.02\Pi|\nabla X_i|^2$，未截帽，$\Gamma_w=(h/2)\sum_{k\ne0}w_k|f_k^*|^2$。对 $G=N(0,(Q+.6)^{-1})$，[已保护分母](../tangent/price.py) 给 $d\pi/dG\le e^{.54}/.62632568<2.74$。记 $m_w=E_G\Gamma_w,\ s_w^2=2.74\operatorname{Var}_G\Gamma_w,\ U_w\ge\|\Gamma_w\|_{4,\pi}$。对所有非负的 $Z$，即使它依赖完整过去，

$$
 E[\Gamma_w Z]\le m_w E Z+s_w\|Z\|_2 .
$$

因此
$E\|u_i^\perp\|_w^2\le\sigma^2(m_w E K_i+s_w\|K_i\|_2)$，
$\|\|u_i^\perp\|_w\|_4^2\le\sigma^2 U_w(E\kappa_i^8)^{1/4}$。
$U_w$ 用 [单个 Fourier 模八矩](../tangent_source/q4.py) 在全部非零模作三角。被动场只需单场平稳，无前缀条件高斯假设。

[壳矩阵](formula.py) 只用整数枚举未截帽的 $\Gamma_w$。令 $p_k=(q_k+.6)^{-1}$，$c_{ij}=-9i\cdot j$，$w$ 在零模及截带外取零。去掉整体因子 $\delta=.001(.02)^2/2$ 后，Wick 二阶收缩
$t_i=\sum_j w_{i+j} c_{ij}^2 p_i p_j$。
均值为 $2\sum_i t_i$，二阶方差为 $32\sum_i t_i^2$。四阶方差为

$$
 \frac{24}{9}\sum_{i+j+k+l=0} p_i p_j p_k p_l
 (w_{i+j} c_{ij}c_{kl}+w_{i+k}c_{ik}c_{jl}+w_{i+l}c_{jk}c_{ij})^2 .
$$

所有非零有序闭合四元组都计入，实际枚举无序四元组并乘回排列数。给均值乘 $\delta$，方差乘 $\delta^2$。上述结果和 [两条单独加权收缩](weights.py) 用分数交叉核对。


[有限移位、三次收缩和复算](LAGS.md) 给出其余步骤。[不同速度的试验](ALTERNATIVES.md) 另行记录，不能和本表交叉使用。
