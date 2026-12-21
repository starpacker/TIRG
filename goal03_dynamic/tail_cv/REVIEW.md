# 真实稳态高阶矩的全域复核与改进

设 $y=X_0-.824,\ z=X_0,\ \phi=X-ze_0,\ v=\|\phi\|^2,\ U=y^2+.115v$。在[既有耦合矩](../channel/orbit.py)成立的同一事件上，以下是原三维有限盒、连续时间稳态的上界。

| 量 | [原认证](../tail/lyapunov.json) | 按混合矩分别计价 | 再用零模对偶 |
|---|---:|---:|---:|
| $\mu U^6$ |12319.575|10888.602|10173.320|
| $\mu U^7$ |175029|148335.843|137343.920|

原 6 至 12 阶全部重新通过独立点态认证。[checked.json](checked.json) 保留原认证的分区深度及新上界分数，new 中 upper 和 dual_upper 对应后两列。数字均是稳态矩上端，尚不能确定有符号传播余项。未访问轨迹、重抽样或添加新的置信事件。

## 从原坐标直接微分

令 $k=\langle\phi,K\phi\rangle/v$，当 $v=0$ 时可任取 $k\in[9,81]$。对任意多项式 $f(y,v)$，用[原生成元](../lag_cv/PROOF.md)直接算得
$$
 Lf= A_k f-\frac{f_v}{3}\|\phi^2-v\|^2
 -\frac16\langle\phi^2-v,(f_y+6zf_v-.12f_vK)\phi\rangle ,
$$
其中
$$
 A_k f=f_{yy}+4vf_{vv}+244f_v
 +(-z-z^3/6-zv/2+.02kv)f_y
 +2v(-1-k-z^2/2-v/6)f_v.
$$
系数 244 来自 122 个非零实方向。主动非零模项使用 $2\langle\phi,|\nabla\phi|^2\rangle=\langle\phi^2,K\phi\rangle$。此处 $\phi^2$ 取完整空间乘积。

取 $H=(y-s)^2+dv,\ f=H^j,\ d>0$。以 $-\frac{f_v}3\|\phi^2-v\|^2$ 完成平方，上端的额外项是
$$
 \frac{jH^{j-1}v}{48d}
 \sum_\lambda \rho_\lambda[2(y-s)+d(6z-.12\lambda)]^2 ,
 \quad \rho_\lambda=\|\Pi_\lambda\phi\|^2/v .
$$
公式在 $H=0$ 处连续延伸。原程序采用 $\sum\rho_\lambda\lambda^2\le81k$，因此方括号平方平均上界为 $[2(y-s)+d(6z-.12k)]^2+.12^2d^2k(81-k)$，对 k 仿射。代入 $s=0$、$j=p-1$，按 $U^p$ 除，$\nabla H$ 的平方贡献为 $4(p-2)H^{p-3}(y^2+d^2v)$ 再乘 $p-1$。原程序的径向因子 $r^4$、最高次项符号和生成元乘子一致。原 Bernstein 表的 $r=s'/(4(1-s'))$ 只需按 $4^b\binom nb$ 除第 b 列，$2^n$ 放大后的二分不影响符号。未发现代价或认证方向错误。

在新计算中保留 $\lambda^2\le90\lambda-729$，等价于直接使用平方平均在两端点的线性插值。故检查 $k=9,81$ 时可在方括号里直接代入端点且无额外项。记所得两式为 $B_k(f)$。

## 逐项定价与全域检验

[prices.json](prices.json) 的 terms 每行是 $(j,d,s,c)$，costs 每行是 $(i,l,a,b)$。$b$ 是 $\mu[y^{2i}(.115v)^l]$ 的既有上端。对两个端点逐一验证
$$
 R=\sum a y^{2i}(.115 v)^l-U^p-\sum c B_k(H^j)\ge0 .
$$
所有 $a,c$ 非负。点态不等式直接给
$U^p\le\sum a y^{2i}(.115 v)^l-L\sum c H^j$。
积分使用真实稳态的多项式不变性，所需矩由已有[指数尾控制](../../research154/)保证。旧的 b 由 [static_mom.py](../six_defect/static_mom.py) 对零模和非零模的高斯腿与位移腿分别二项展开后逐项重算，未将它们当成独立变量。新 b 仅替换下面的纯零模六、八阶项。

[pilot.py](pilot.py) 是搜索系数的近似线性规划，网格只给候选。唯一验收使用 [verify.py](verify.py)，与原程序的变量和多项式构建均不同。对 $s'\ge0$、$0\le t\le1$ 考虑四张图
$$
 (y,.115v)=(\pm 3s',9s'^2 t),\qquad
 (y,.115v)=(\pm 3s't,9s'^2).
$$
它们覆盖所有 $y\in\mathbb R,v\ge0$。抽去最小公共径向幂，代入 $t=w/(1+w)$ 并清分母，再在两条非负实轴交替细分。对当前变量 z 的 n 次式，左右子问题分别用
$z\mapsto z/(2+z)$ 并乘 $(2+z)^n$，以及 $z\mapsto1+2z$。当系数全非负便足以判定整块符号。所有计算为有理数或整数。边界依连续性恢复。对原程序则使用弱谱界及 $s=0$ 的原式验证。

## 纯零模的一维对偶

在[已有耦合](../channel/orbit.py)下 $|y|\le G+S$，$G=|N(0,1/2.974)|$，$S$ 是原位移全范数。无需 G 与 S 独立。选
$$
 h_6(s)=239s^4+21.4s^6,\quad h_8(s)=440s^4+1620s^6+.04s^{10}.
$$
则
$$
 \mu |y|^p\le E h_p(S)+E\sup_{s\ge0}[(G+s)^p-h_p(s)] .
$$
[longitudinal.py](longitudinal.py) 的第一项按同一耦合的 orbit.base 计价，第二项只积分一维高斯。对 $0\le G\le6$、$s\ge18$，最高次惩罚已超过 $(4s/3)^p$。在剩余有限区间，上确界是 G 的非负凸函数。按间距 .02 用弦线包络，以[一维高斯尾及截断一阶矩](../late_cv/fallback.py)作精确向外积分。在每一段 s 区间用中点切线下包 $h_p$，剩余凸函数的最大值只需查两端。若 $G>6$，取 $s\ge3G$ 仍由最高次惩罚控制，否则用 $(4G)^p$。尾价至多 $24^p E[(G/6)^{12}1_{G>6}]$。由此得到
$\mu|y|^6\le5.583730,\quad \mu|y|^8\le43.392165$。

运行以下命令即从保存的有理价格复算原始与新增各界。无需重新执行搜索。

~~~text
python -B -X utf8 goal03_dynamic/tail_cv/verify.py
~~~
