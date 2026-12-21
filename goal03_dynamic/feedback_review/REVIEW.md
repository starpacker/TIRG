# 反馈流矩复核

原三维连续稳态上，显式无散流 $U_f$ 的四、六范上端可取 3.5714454562285 与 7.2208278724638。[独立程序](verify.py) 没有导入反馈流实现或其计算函数，直接读取同一 Stein 耦合的径向与角向矩。另核对了八、十、十二范。此处只核对 [flow_moments.py](../feedback/flow_moments.py)，反馈控制及整条路径的代价须另证。

## Wick 平方

写 $X=Z+W,\ G=Z-.824e_0$。令 $u_{ij}$ 为 [Hodge 核](../hodge/PROOF.md) 的两个有序项之平均，若 $i+j$ 在球外则置零。于是 $U_{f,k}(Z)=\sum_{i+j=k}u_{ij}:G_iG_j:$。写 $q_i=2.974+K_i$。在白化的共轭 Fourier 坐标中，$\|U_f(Z)\|^2$ 只有零、二、四阶。二阶系数为 $d_i=4\sum_j u_{ij}^2/(q_iq_j)$，常数为 $\sum_i d_i/2$。二阶 HS 范为 $(\sum_i d_i^2)^{1/2}$。四阶有序对称核直接按三种配对计算，
$$
 f_{abcd}=\frac{u_{ab}u_{cd}+u_{ac}u_{bd}+u_{ad}u_{bc}}
 {3\sqrt{q_a q_b q_c q_d}},\qquad a+b+c+d=0.
$$
枚举 25463 个可能有贡献的无序四元组，按 $24/\prod n_i!$ 加权累加 $f^2$，无需取整 $u_{ij}$。三阶次 HS 范向上至 18 位分别为 1.054841076764200501、.202168978951349444、.049660519000363066。用 [Wick 图估计](../stein/PROOF.md) 后改以普通单项式直接计算一维 Hermite 主项的 $p/2$ 阶矩。

## 一阶位移

令 $D_0=z,\ D_i=K_i+\kappa\ (i\ne0)$。线性项为 $R D^{1/2}W$，$R_{ki}=2u_{i,k-i}G_{k-i}/\sqrt{D_i}$，缺失槽为零。虽然 Z 有位移，平方核已在 G 上 Wick 排序，故 R 是中心高斯矩阵。W 可与 G 相关。原实现选 $1/r+1/j\le 1/p$ 使用 Hölder，复核逐项检查该约束。

对厄米扩张 $H$，$\Sigma=E H^2$ 是对角阵，因不同输出在同一列取不同高斯动量，行同理。其对角为行或列上的方差之和。设 $j=2m$，$\sigma=\|\Sigma\|_{\rm op}$，则
$$
 E\|R\|_{\rm op}^j\le\tfrac12 E\,\mathrm{tr}(H^j)
 \le\tfrac12\min\{(j-1)!!\,\sigma^{m-2}\mathrm{tr}(\Sigma^2),
                 (j-1)^m\mathrm{tr}(\Sigma^m)\}.
$$
第一项由 [高斯迹递推](../stein/PROOF.md) 自四阶起用谱上端。第二项在 $E\,\mathrm{tr}(H^j)\le(j-1)E\,\mathrm{tr}(\Sigma H^{j-2})$ 中直接作 Schatten 及概率 Hölder。二分之一来自正负奇异值配对。

写 $s=\|W\|,\ w=\|W_\perp\|,\ T=\langle W,KW\rangle$。平方范为 $z s^2+[T+(\kappa-z)w^2]$，方括号在 $0<z\le9+\kappa$ 时非负。对第 a 次幂，先用 $(81+\kappa-z)^{a-1}w^{2a-2}$ 控制前 $a-1$ 个因子，再将最后一个括号内的负项舍弃。这样在 $\kappa=0,z=1$ 时仍成立。所需矩为 $A_{r,a}=E s^{r-2a}w^{2a}$、$B_{r,a-1}=E s^{r-2a}w^{2a-2}T$，可取 $A_{r,a}\le B_{r,a-1}/9$。四、六范的位移因子上端为 1.496588、2.478636。

## 二阶位移

$u_{00}=0$。单个零输入贡献至多 $2\max_i|u_{0i}|\,|W_0|w$，令 $x=w^2/s^2$ 用 $A_{2p,j}$ 乘 $\max x^{p/2-j}(1-x)^{p/2}$ 得 p 阶矩。两个非零输入按输出槽 Cauchy 得
$$
 \|U(W_\perp,W_\perp)\|\le
 (T+\kappa w^2)\max_k\sqrt{\sum_{i+j=k,\ i,j\ne0}
 \frac{u_{ij}^2}{(K_i+\kappa)(K_j+\kappa)}} .
$$
此处 U 指双线性核，常数已在纯高斯项内。利用 $T\le81w^2$ 支付前 $p-1$ 个因子，剩下 $B_{2p,p-1}+\kappa A_{2p,p}$。矩输入来自 [径向](../stein_diss/block.json)、[角向](../stein_perp/PROOF.md) 和[高阶延拓](../grad_y_ext/PROOF.md) 的同一个耦合。

运行下式核对 [verified.json](verified.json)。所有取根以整数幂认证，五个阶次的高斯、线性、二次、总计四项独立上端均不高于原表，差小于 $10^{-11}$。

~~~text
python -B -X utf8 goal03_dynamic/feedback_review/verify.py
~~~
