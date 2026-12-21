# 共同的场幅和梯度支持线

对 [burn_stein](../burn_stein/PROOF.md) 的同一稳态耦合，记
$s=\|W\|,\ w=\|W_\perp\|,\ d=|W_0|,\ T=\langle W,KW\rangle$。本模块给出 $p=2,4,\ldots,14$ 的联合约束，适用于非负幂。测试代价依赖方向的方式不同，因此不把同刻静态项的改进倍数套到跨时间积分。

## 支持线

令 $S=Es^p,\ J=Es^{p-2}T$。按 [strong_static 第二节](../strong_static/PROOF.md) 的凸凹切线，得到 174 条
$$
 S/X+J/Y\le 1,\qquad X,Y>0.
$$
[supports.json](supports.json) 的每一行依次为 $t,x,z,X,Y$。采用上游同一生成元的不等式，保留四次耗散；首三列只作正有理参数，程序从头复算 X、Y 并向上舍入。对任意 $0\le u\le1$，由 Hölder 和加权算术几何平均
$$
 E[s^{p-2u}T^u]\le ((1-u)X)^{1-u}(uY)^u .
$$
零次幂取 1。代码取 $u=0,1/24,\ldots,1$，同一 u 对所有支持线取小。另有各个原有混合矩
$Es^{p-2j}w^{2j},\ Es^{p-2j}w^{2j-2}T$，来自 [transfer.json](../burn_stein/transfer.json) 的 steps[j] 两列。

## 任意非负幂

写 $x=w^2/s^2,\ v=T/w^2$，在分母为零时任取相应连续值或令 $v=9$。有 $0\le x\le1,\ 9\le v\le81$。以上输入矩全部可以写成
$$
 E[s^p x^{i_l}v^{j_l}]\le m_l
$$
的形式。对给定 $a,b,c,e\ge0,\ 0<q=(a+b+2c+e)/p\le1$，目标为
$$
 \|s^a w^b T^c d^e\|_{1/q}
 =\big(E[s^p(1-x)^\alpha x^\beta v^\gamma]\big)^q,
 \qquad (\alpha,\beta,\gamma)=(e,b+2c,2c)/(2q).
$$
取任意非负有理权 $\lambda_l$，总和为 1，令 $b_*=\beta-\sum_l\lambda_l i_l\ge0,\ g_*=\gamma-\sum_l\lambda_l j_l$。对 x、v 求剩余幂的最大值，应用 Hölder 得
$$
 \|s^a w^b T^c d^e\|_{1/q}
 \le\prod_l m_l^{q\lambda_l}
 \left[\left(\frac\alpha{\alpha+b_*}\right)^\alpha
       \left(\frac{b_*}{\alpha+b_*}\right)^{b_*}
       \max(9^{g_*},81^{g_*})\right]^q ,
$$
当 $\alpha+b_*=0$ 省去两个分数。若 $q=0$，直接返回 1。这个价格也上包一阶期望。

[angles.py](angles.py) 的浮点搜索只用来选择一组有理权。按 $\sum\lambda_l j_l$ 是否大于 $\gamma$ 分开考虑，将相应的对数价格投影到 $(i,\log m)$ 的下凸包。跨越两侧的线段可在 $\sum\lambda_l j_l=\gamma$ 处分割。凸包上的点及相邻点混合都可作候选。最终重新检查全部权值、幂和 $b_*\ge0$。对正有理幂，非整幂指数在 $2^{-53}$ 网格按底数大小选择不利方向，二次根式和乘法逐次用 $10^{-25}$ 定点外舍入。此法不要求凸包搜索得出最优值。

## 接口和测试

[angles.py](angles.py) 仅加载已验证的两个静态输入表。以下接口没有读写任何轨迹数据。

* **mixed(p,a,b,c,zero=0)** 给上文目标，其中 zero 是 e。
* **displacement(A,B,R,theta)** 返回 $\|d^A w^{B-\theta}T^{\theta/2}\|_{R/(A+B)}$ 的上端，可传给 [weighted_force](../force_review/weighted_force.py)。
* **curl_angle(a,b,m,r)** 给 $d^a w^b\|\Omega(W)\|_{\rm HS}^m$ 在 $r/(a+b+m)$ 阶的上端。由 [score_pde](../score_pde/PROOF.md) 的 $6.8832T$ 逐场费用即可。这里可一次取完 m 条梯度腿，超出一个梯度矩的部分由 $v\le81$ 自动处理。
* **slot_angle(a,b,u,r)** 给 $d^a w^b\prod S_k^{u_k}$ 在 $r/(a+b+\sum u_k)$ 阶的上端，三个壳为 $9,18,45$。设 $m=\sum u_k$。对任意 $0\le t\le m$，分别以 $\sum S_k^2\le w^2$ 和 $\sum kS_k^2\le T$ 做加权算术几何平均，得
$$
 \prod S_k^{u_k}\le w^{m-t}T^{t/2}
 \prod (u_k/m)^{u_k/2} k^{-tu_k/(2m)} .
$$
$m=0$ 时直接省去壳因子。可在原 [moments](../collapse/moments.py) 中替换 angle 函数。

固定 [strong_score](../strong_score/REPORT.md) 的参数与已选取的物理矩，12 个加权速度二矩上端降约 0.1% 至 0.4%。对三个壳的 $\mu U |D_i|^4$，价格由 1073.002、752.719、386.148 降至 1045.412、731.792、374.329 以下。对照见 [source.json](source.json) 及 [force.json](force.json)。只为两个独立分支对照，未在此目录合并进总时间核。没有新增抽样、初态假设或物理步长近似。

仓库根目录分别运行

```powershell
python -B -X utf8 goal03_dynamic/strong_angular/supports.py
python -B -X utf8 goal03_dynamic/strong_angular/verify.py
python -B -X utf8 goal03_dynamic/strong_angular/sample_costs.py source
python -B -X utf8 goal03_dynamic/strong_angular/sample_costs.py force
```

前两项输出对照同名 JSON，第二项核对全部支持线与 959 个整数幂的乘积。最后两项分别对照 source.json、force.json。可用 supports.py 的 --propose 重新提议参数，非证明步骤。
