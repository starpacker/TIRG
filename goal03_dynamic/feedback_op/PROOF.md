# 真实边缘上二次流的高阶矩

在[原三维连续主动稳态](../hodge/PROOF.md)，保留同一二次向量场 $U_f$，按实 Fourier 空间二范得到
$\|\|U_f\|\|_4\le2.297919,\ \|\|U_f\|\|_6\le3.971358$。
[总回执](cost.json)中的 cost[p].upper 可代入原相机控制费用。这里没有换物理过程，没有新增样本，控制后的路径误差仍需另计。

设 $K_i=9|i|^2,\ q_i=K_i+2.974$，$S=\{i:K_i\le81\}$，$N=S\setminus\{0\}$。令 $k=i+j$，$k\notin S$ 时 $U(i,j)=0$，否则
$$
 U(i,j)=\frac{(K_i-K_k)q_i+(K_j-K_k)q_j}{50(q_i+q_j+q_k)}.
$$
[同一 Stein 耦合](../stein/PROOF.md)给 $X=Z+W$，$Z=.824 e_0+G$，$G$ 的共轭高斯腿方差 $1/q_i$。记 $W=d e_0+u,\ \rho=\|W\|,\ w=\|u\|,\ T=\langle W,KW\rangle$，$u_0=0$。二次流为正常序多项式，故
$$
 (U_f(X))_k=(U_f(Z))_k+
 \sum_{i+j=k}2U(i,j)G_j W_i+\sum_{i+j=k}U(i,j)W_i W_j .
$$
第一项沿用[高斯 Wick 价格](../feedback/flow_moments.py)，后二项共用[混合多项式矩](../stein_perp/PROOF.md)和[延拓](../grad_y_ext/PROOF.md)。下文所有根式用整数幂核验上端，分母取经整数幂检查的正有理下端。

## 一　共轭输入的二次项

对目标 p，设 $z_i=K_i^{1/(2p)}u_i$，$a_{ij}=|U(i,j)|/(K_iK_j)^{1/(2p)}$。由 Hölder，
$$
 \left\|\sum_{i\in N}|z_i|^2\right\|_p
 \le (E w^{2p-2}T)^{1/p}.
$$
输出零模的绝对值上端为 $\alpha\sum |z_i|^2$，$\alpha=\max_{i\in N}a_{i,-i}$，因为 $U(0,0)=0$。输入含单条均匀腿的整个向量另付 $2\max_{i\in N}|U(0,i)|\,\||d|w\|_p$，使用[同一角向上界](../grad_y_ext/sharp.py)的 mixed_du。

对其余非零输出，取 $x_k$ 在 N 上正且立方群不变，在球外和零模为零。令
$$
 c_{ij}=\frac{2a_{ij}x_{i+j}}{a_{ij}x_{i+j}+a_{i,-j}x_{i-j}} .
$$
双零时取零。分子非零时 $a_{ij}^2/c_{ij}=(a_{ij}^2+a_{ij}a_{i,-j}x_{i-j}/x_{i+j})/2$。对每个输出用带权 Cauchy，且 $c_{ij}+c_{i,-j}\le2$、$|z_j|=|z_{-j}|$，所以非零输出的平方范至多
$$
 \beta(\sum|z_i|^2)^2,\quad
 \beta=\max_{k\in N}\frac{1}{2x_k}
 \sum_{i+j=k,\ i,j\in N}
 \frac{|U(i,j)|^2 x_k+|U(i,j)U(i,-j)| x_{i-j}}{(K_iK_j)^{1/p}} .
$$
[quadratic.py](quadratic.py) 在九个非零立方轨道构造正系数矩阵上端，44 轮整数乘法只选择 x，最后逐行验证比值。两个 $K=81$ 轨道分开。联合乘子为 $\sqrt{\alpha^2+\beta}$。[二次上端](quadratic.json)在 p=4、6 分别小于 .383502 和 1.184554。

## 二　线性项的输入质量

取 $D_i=.02+K_i^{2/r}$，$Y_{ki}=2U(i,k-i)G_{k-i}/\sqrt{D_i}$，球外 G 为零。真实线性修正为 $Y D^{1/2}W$。对偶数 $l\le r$，先用
$$
 \|D^{1/2}W\|^2\le .02\rho^2 +w^2(T/w^2)^{2/r}.
$$
$w=0$ 用连续延拓。对 $l/2$ 次幂展开的第 j 项，去掉常数和组合数后为
$$
 E[\rho^{l-2j}w^{2j}(T/w^2)^{2j/r}]
 \le A_{l,j}^{1-2j/r}B_{l,j-1}^{2j/r},
$$
$A_{l,j}=E\rho^{l-2j}w^{2j}, B_{l,j-1}=E\rho^{l-2j}w^{2j-2}T$。$j=0$ 直接取整体径向矩。对 $p=4$，取 $r=6$，Gaussian 算子阶 $h=18$，位移取 4、6 阶范的 $1/3,2/3$ 次幂乘积，倒数和 $1/18+1/12+1/9=1/4$。其余 $p=6,8,10,12$ 分别取 $(r,h)=(8,24),(10,40),(12,60),(16,48)$，满足 $1/p=1/r+1/h$。没有使用 Y 与 W 独立。

## 三　分块迹递推

记 $\mathcal A$ 为 Y 的自伴扩张，$V=E\mathcal A^2$。两块方差对角分别为矩阵 $4U(i,k-i)^2/(q_{k-i}D_i)$ 的行和、列和，不同动量正交。令 $t_m=E\operatorname{tr}(YY^*)^m$，扩张迹是两倍。由[实高斯分部及算术几何平均](../stein_square_review/REVIEW.md)，
$$
 t_m\le(2m-1)E\operatorname{tr}(V\mathcal A^{2m-2})/2,\qquad
 t_2\le 3\operatorname{tr}(V^2)/2 .
$$
这适用于矩形矩阵的实 Fourier 复表示。对两块分别写 $Q=YY^*,Y^*Y$，其方差对角为 $v_i$。任取 $c\ge0$，有
$$
 E\sum_i v_i(Q^{m-1})_{ii}\le
 c\,t_{m-1}+
 t_{m-1}^{(m-2)/(m-1)}
 \sum_i(v_i-c)_+(E Q_{ii}^{m-1})^{1/(m-1)} .
$$
因为 $(Q^{m-1})_{ii}\le Q_{ii}\|Q\|^{m-2}$，再用 Hölder 和 $\|Q\|^{m-1}\le\operatorname{tr}Q^{m-1}$。两块可分别在零和各自方差上端中选 c。这样高方差单行不必支配其余全部行。

每个 $Q_{ii}$ 都是一组 $a_j|\sqrt{q_j}G_j|^2$ 之和，权重为前述矩阵的相应条目。正负腿共轭，真实两个实高斯的权重是 $(a_j+a_{-j})/2$，零模只出现一次。若某腿缺失则权重补零。对 n 阶累积量 $2^{n-1}(n-1)!\sum_j a_j^n$，以未平均的两权重替代平均值只会增大上端。由非负累积量的递推上包所有 $E Q_{ii}^l$。实作只按完整立方轨道复用相同行，方差条目先向上取整。最终 $\|\|Y\|_{\rm op}\|_h\le t_{h/2}^{1/h}$。[线性回执](linear.json)由 [linear.py](linear.py) 生成，p=4、6 分别小于 .856281 和 1.635343。

## 复算

在仓库根运行 python -B -X utf8 goal03_dynamic/feedback_op/verify.py。依次独立重算 quadratic、linear、cost 三表，核对总价覆盖三个分项。Gaussian 中心取已有 feedback/flow_moments.json 的 gaussian 字段。没有改变验收条件或用该稳态向量的矩代表时间方向信号。
