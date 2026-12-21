# 反向标记的独立核验与极化改进

在固定三维连续稳态下，曝光内至少五个普通均匀槽的动态价格从 $1.917987$ 降为 $1.768250$。单位为 $10^{-6}$ 的 $E[O_\Sigma]/h^2$。原时间核、标记、读出和真实半群均保持不变。本项替换[联合流价格](../density_current/price.json)，不能与原价相加。其余历史、准备段和离散误差不在本次估计内。

## 1　联合流证书的独立复核

沿用[联合流推导](../density_current/REPORT.md)的 $Y=X-.824e_0$，$K_i=9|i|^2$，$m=2.974$，$q_i=K_i+m$，$\mu=r\gamma$。记 $\xi_i=4K_i/q_i^2$，$w=.9$，$\delta_i=w\xi_i$，$U$ 为显式二次流，$\delta_\gamma$ 为高斯负散度。所有内积按 123 个实坐标，等价于共轭 Fourier 坐标求和。直接分部得
$$
 N(f)=\sum_i\xi_i\|\partial_i f-U_i f\|_{2,\gamma}^2
      =\gamma\langle\nabla f,\xi\nabla f\rangle+\gamma Z f^2,\qquad
 Z=\sum_i\xi_i|U_i|^2-\delta_\gamma(\xi U).
$$
本页 Z 是随机多项式。故原联合势确为 $\delta_\gamma(D-\delta U)+\sum_i\delta_i|U_i|^2$，加号来自平方末项。$\delta_i$ 在势中必须保持精确，只在导数吸收和标量上界中用
$\delta_i\le\lambda(1-t_i^2)\le\delta_i/(1-10^{-17})$。其中 $t_i$ 是 $\sqrt{1-\delta_i/\lambda}$ 的 32 位小数下取整。

[review.py](review.py) 把原矩阵取到 $10^{-12}$ 最近格，对角另扣矩阵阶数个格，按反向次序无分数消元。对称取整误差绝对行和至多为阶数的一半，故正主元给原阵正定。核对三、四次约束时直接取每个有符号轴置换轨道上排序最小的单项式，合并所有贡献。群平均后各轨道内系数相等，所以只需检验轨道总和为零。另按 $(0,i)$ 检查
$$
 K_i e\,\partial_i A_i=-q_i\delta_i\partial_i U_i,\qquad
 \partial_i U_i=-2em K_iY_0/(2q_i+m),\qquad e=.02.
$$
主动场在试向量中乘 $t_i K_i e/(K_i+m+\kappa)$，故剩余迹为
$\sum_i\delta_i(1-t_iq_i/(K_i+m+\kappa))\partial_i U_i$。舍弃此迹会改变标量界。

按[原分段校验](../density_gauge/audit.py)的有理插值工具，另以五个节点恢复每格两个四次多项式的 Bernstein 系数。对 $W>0$ 且 $1-4Wv>0$，用 $2Wz\ge1$ 或 $v\le z-Wz^2$ 检验 $(1-\sqrt{1-4Wv})/(2W)\le z$。两条外半轴各检验所有幂系数非正。共通过 522 个正主元、53 个三次轨道、781 个四次轨道、122 个非零壳输出上的迹、135 个壳矩阵主子式与 1500 个控制点，详见 [audit.json](audit.json)。由此保留 $B_*=89.073975390287083$。

## 2　保留原试向量的交叉项

沿用[十方向](../density_resolve/PROOF.md)的 $g=1+u$ 和 $H=\nabla^*\nabla$。在[逐壳式 (4)](../density_multiply/PROOF.md)取 $R=144,C=1.02$，$\Delta=B_*/2-b$，以 $M(\alpha)$ 表示该二次式在许可区间上的最大值。上节给
$$
 N(r-\alpha g)\le 2M(\alpha)/w.
$$
记 $H_\xi=\nabla^*\xi\nabla$，$s_0=\gamma Z=\sum_i\xi_i\gamma|U_i|^2$。极化并分部得到
$$
 N(r)\le 2M(\alpha)/w+2\alpha\mu P-\alpha^2 N(g),\qquad
 P=(H_\xi+Z)g,\qquad\alpha\ge0.
$$
因 $N(1)=s_0$ 且 $N(g,1)=\gamma gZ$，有
$$
 N(g)\ge\frac{(s_0-\|u\|_{2,\gamma}\sqrt{\gamma Z^2-s_0^2})_+^2}{s_0}.
$$

[polar.py](polar.py) 为不另用平稳得分的对照。直接取 $N(g)\ge0$，对 P 用高斯均值加 $\sigma=\|r-1\|_{2,\gamma}$ 乘标准差。对 $Z_i u_j$ 收缩 $\ell$ 边，$d=i+j-2\ell$ 阶的二范上端为
$\binom i\ell\binom j\ell\ell!\sqrt{d!/(i!j!)}\,\|Z_i\|_2\|u_j\|_2$。同一输出阶合并后再按阶正交。$H_\xi$ 每条腿的特征值 $q_i\xi_i\le324/83.974$，一次项只含零模所以被消去。$Z_4$ 的有序核先不对称化，以固定配对直接求范，平方不超过 $6\sum_i(\xi_i\gamma |U_i|^2)^2$。得到 $\gamma P\le .138233$、$\operatorname{sd}_\gamma P\le .815271$。此对照的动态价格为 $1.841625$。

## 3　用真实稳态 Fisher 恒等式估计混合项

取平均为零的辅助多项式
$$
 A=H^{-1}(H_\xi u + Z-s_0).
$$
这里 A 表示标量，与第 1 节的主动试向量分开。$P=s_0+HA+Zu$，高斯分部给
$$
 \mu P\le s_0+
 \sqrt{\mu|\nabla\log r|^2\,\mu|\nabla A|^2}+
 \sqrt{\mu Z^2\,\mu u^2}.
$$
由[真实平稳分部](../density_score_bound/PROOF.md)有 $\mu|\nabla\log r|^2=2\mu V$，$V=\delta_\gamma D/2$。取[已冻结的 V_control](../density_resolve/split.json)给出的 $\psi_0$，$P_0=b-V+L\psi_0$，L 是真实生成元。由 $\mu L\psi_0=0$，
$$
 2\mu V\le 2(b-\gamma P_0+\sigma\operatorname{sd}_\gamma P_0)
 \le5.901095646916195012.
$$
这里重用十方向的原 Gram 矩阵，仅以[频带 144](../density_high/REPORT.md)更新 $\sigma$。上述 Fisher 恒等式和多项式分部可按引用的真实尾界局部化。

### 显式核与核算

写 $C_i(j,k)=(q_j(q_j-q_i)+q_k(q_k-q_i))/(50(q_i+q_j+q_k))$，$j+k=i$。对 $i\ne0$，这是 $U_i$ 作用在未经白化的有序 Wick 腿上的系数。$\xi_0=0$ 故零输出可以略去。闭合词总动量为零。Z 的常数为 $s_0$，一次核为零，其余核为
$$
 \begin{aligned}
 Z_2(k,-k)&=4\sum_{i+j+k=0}\xi_i C_{-i}(j,k)^2/q_j,\\
 Z_3(i,j,k)&=-\tfrac13\sum_{\rm cyclic}q_i\xi_i C_{-i}(j,k),\\
 Z_4(i,j,k,l)&=\tfrac13\sum_{(a,b)|(c,d)}
   \xi_{a+b} C_{a+b}(a,b) C_{c+d}(c,d).
 \end{aligned}
$$
末式按三个无序二分求和，合动量在球外时该项取零。二次核来自四种单边收缩。三次核来自负高斯散度，只产生升阶项。四次核是原乘积的完全对称化。

[station.py](station.py) 逐个闭合词取 $u$ 的原有序核 $x$ 与 Z 的有序核 $z$。令 $\Lambda=\sum q_i$，$b_\xi=\sum q_i\xi_i$，则非空词的 A 核 $f=(xb_\xi+z)/\Lambda$，保持两个来源的相对符号。若 n 阶词重数为 w，包括群轨道和有序位置，u 与 Z 的白化核质量分别为 $wx^2/\prod q_i$ 和 $wz^2/\prod q_i$。计算梯度时将每个槽依次选作导数槽 v，输出为 $-v$，质量是
$$
 nw f^2 q_v/\prod q_i .
$$
因导数系数为 n，标记槽在 n 个位置上均分有序重数。原 $u$ 范平方与十方向 Gram 的值逐分数相等。含全零词的三、四次轨道分别为 54、782 个。

用[四顶点配对](../density_multiplier_t/PROOF.md)逐一给 $F=u,Z,\nabla A$ 的 $\operatorname{Var}_\gamma|F|^2$ 上端。标量场输出按零动量计。每个分箱的正质量在 $10^{-32}$ 格向上取整。再用 $\mu|F|^2\le\gamma|F|^2+\sigma\sqrt{\operatorname{Var}_\gamma |F|^2}$，得到
$$
 \mu u^2\le .005298,\quad
 \mu Z^2\le .727998,\quad
 \mu|\nabla A|^2\le .005011.
$$
以未舍入输入计算，$\mu P\le .365237369170578638$，$N(g)\ge .103298182917998088$。取 $\alpha=19/20$ 后的[回执](checked.json)为
$$
 N(r)\le10.919995438606527,\quad
 \sqrt{N(r)\sum_i\|F_i\|_{2,\gamma}^2/(n_i\xi_i)}
 \le1.287362786075005.
$$
此处 $F_i$ 为原三壳标记下的有符号未来条件期望，取[相同输入](../density_multiplier_t/checked.json)的 units 第一行。再加真实余速球和显式球心，最终价为 $1.768249651765406639$。只替换非同时价，不改变静态项及其条件。没有新增轨迹、抽样或时间离散化，没有得出完整 A 或 KL 的符号。

## 4　复算

仓库根执行以下命令。以原有 Gram、分段函数、十方向系数和相机时间核价格为输入，默认重算内层回执，另按已公布端点复算两种外层总价。

~~~powershell
python -B -X utf8 goal03_dynamic/density_current_check/verify.py
~~~

单独运行 review.py 或 station.py 可查看分项。只有显式加 --write 且文件不存在时才会创建对应回执。
