# 分层熵能否直接取代密度梯度

**在三维原盒中，保留均匀场的准确边缘梯度费，再把每个非零模的条件梯度替换为高斯对数 Sobolev 熵费，仍允许很大的密度误差。** 这是对这一种松弛的反例，不是物理稳态反例。

置 $a=X_0,\ Y=X-.824e_0,\ Q=K+m,\ m=2.974,\ D=B+QY,\ V=\delta_\gamma D/2$，其中 $\delta_\gamma D=QY\cdot D-\operatorname{div}D$。真实密度比 $r=d\mu/d\gamma$ 有 $Z=\gamma r^2$。用 $r$ 测试稳态方程得
$$
 \mathcal E=\gamma|\nabla r|^2=\gamma Vr^2 .
$$
因而 $\nu=r^2\gamma/Z$ 需要满足 $I=E_\nu V$，其中 $I=\mathcal E/Z$ 为相对 Fisher 信息的四分之一。等式需要[密度与导数尾部](../density_form/PROOF.md)允许分部。令 $\nu_0$ 为 a 边缘，对 $\sqrt{d\nu_0/d\gamma_0}$ 计算的梯度平方积分记为 $I_0$。先用 Cauchy 保留边缘梯度，再对每个实非零分量的条件分布用高斯熵不等式，必要条件为
$$
 I_0+\sum_{i\ne0}\frac{q_i}2 E_\nu
    D_{\rm KL}(\nu_{i\mid a,\mathcal J_i}\Vert\gamma_i)\ \le E_\nu V .
$$
$\mathcal J_i$ 可以是其他非零模的任意子集，甚至可以取全体。对密度比取平方根用 $\operatorname{Ent}(f^2)\le(2/q_i)E|\partial_i f|^2$ 即得各项。该式舍弃了条件形状本身的梯度和条件分布随 a 变化的代价。

## 解析测试

令 $\nu_0=N(3.6,1/m)$，在 $a<3.6$ 时取 $l=8$，另一半取 $l=15$。给定 a 时所有非零模独立、中心高斯、实坐标方差 $1/(q_i+l)$。这满足平移、立方及实场对称性。在零模分界处的跳变仅用于检验上述已松弛的必要条件。也可用平滑单调插值取极限。令
$$
 d=\sum_{i\ne0}(q_i+l)^{-1},\qquad
 T=\sum_{i\ne0} K_i/(q_i+l),\qquad \beta=.824 .
$$
取条件期望时，$KX$ 与非零模的三次卷积按高斯配对，驱动对角导数为零，非零模与梯度平方的奇次项消去。得到
$$
 2E_\nu[V\mid a]=m(a-\beta)[(m-1-d/2)a-m\beta-a^3/6+.02T]
 -(1+ld)[m-1-(a^2+d)/2].
$$
每半边横向熵费为 $\sum q_i[\log(1+l/q_i)-l/(q_i+l)]/4$。$I_0=m^2(3.6-\beta)^2/4$。半高斯前四矩可用 $\sqrt{2/(m\pi)},1/m,2\sqrt{2/(m\pi)}/m,3/m^2$ 和奇次符号计算。对数用 $\operatorname{atanh}$ 的 26 个正项和几何余量。

[回执](checked.json)给 $E_\nu V>50.69322$，$I_0$ 约为 17.03966，横向熵费至多 33.30053，必要条件还富余 .35303。若保留准确横向 Fisher 费，$\sum l^2/(4(q_i+l))$ 平均超过 74.71560，已经违反物理等式 41.06203 以上。故用熵替换会漏掉对本例关键的方差收缩代价。

将测试分布对应的 $r_\nu=\sqrt{d\nu/d\gamma}$ 除以 $\gamma r_\nu$ 归一化。由零模边缘的 Hellinger 亲和度上端，其密度差二范数平方至少 $e^{m(3.6-\beta)^2/4}-1>306.82$。即便仅考虑光滑例子，用有界的精度过渡并缩小过渡区，以上严格差由支配收敛保留。该测试没有施加所有 $\mu Lf=0$ 约束，不能排除[保留这些方程的谱消元](../spectral_gap/REPORT.md)。在仓库根运行 python -B -X utf8 goal03_dynamic/density_layers/test.py。无样本、时间步或初态输入。
