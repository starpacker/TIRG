# 七个同刻轨道在真实三维稳态上的联合估计

原 A 相机的三模、四模静态投影对 $E_\mu O_\Sigma/h^2$ 合计贡献介于
$$
 [-6.55634498115178742576169,\ 5.52580598911650897844806]\;10^{-6}.
$$
这使原 [19 个非恒定方向](../static_bridge/STEIN.md) 中最后七个方向有了同一物理边缘上的上下界。与[其余方向](../zero_bridge/physical.py)合并时要用实际的曲率余量。$1.3110972157034$ 或 $4.3103072536596$ 的余量都不足以覆盖此价格，单位均为 $10^{-6}$。若更强的上游保证余量超过本次贡献下端的绝对值，则这 19 个方向与常数合计可保持严格正余量。投影外的 $T_h$ 和其余动态项仍须另付。仅讨论连续稳态单盒。

## 1　先作真实稳态修正

记 $a=(1,0,0), c=(1,2,0),d=(-1,-1,0)$，$\beta=.824,\ m=2.974,\ K_k=9|k|^2,\ q_k=m+K_k$，$Y=X-\beta e_0$。沿用 [static_bridge](../static_bridge/STEIN.md) 的轨道基 $U_S$，即对零总动量多重集 S 的 Wick 单项式在所有不同立方像中取均值。高斯比较律 $\gamma$ 的中心是 $\beta e_0$，协方差 $Q^{-1}$。下标 $T_r$ 代表 $(a+d,c,d)$ 添 r 个零槽，$H_r$ 代表 $(a,c,d,d)$ 添 r 个零槽。两种标签中的零槽均使用 Wick 次幂。

设 $\mathcal I=\{T_1,T_2,H_0,\ldots,H_4\}$，$c_i$ 取[有理区间](../static_bridge/cert.json)左端点。下文把贡献放大 $10^6$ 倍，以免混淆小数位。取
$$
 P=10^6\left(\sum_{i\in\mathcal I}c_i U_i+
   \sum_{k\in\mathcal C}\frac{b_k}{r_k}L U_k\right),\qquad r_k=\sum_{i\in k} q_i .
$$
$\mathcal C$ 有 30 个轨道，分别为 $T_0,\ldots,T_4$ 和 $H_0,\ldots,H_4$，一至五个纯零槽，壳 $9,18,45$ 各反向对附加 0 至 3 个零槽，以及 $((-1,-1,0),(1,0,0),(0,1,0))$ 附加 0 至 2 个零槽。[probe.py](probe.py) 在投影空间内求解消元系统选取有理 $b_k$，实际证明只需读 [more.json](more.json) 中七项联立的行。试探参数的取值可任意，消元残差也要入账。

$L=\Delta+B\cdot\nabla$ 是真实生成元。高阶稳态矩允许对每个试探多项式先截断再取极限，故 $\mu L U_k=0$。按 [Wick 生成元](../static_bridge/gaussian.py) 展开 $LU_k=-r_k U_k+\mathcal D U_k$，$\mathcal D=(B+QY)\cdot\nabla$。保留每个 $\mathcal D U_k$ 全部零至三条力腿的配对结果，先把同一轨道有符号相加，再取平方。最终 $P=\sum_S t_S U_S$ 有 24,584 个非零轨道，最高十次。常数 $\gamma P=t_\emptyset$ 另用只保留完全配对的公式复核，约 $-.5152694960$。它是计算中心，实际目标还含 $\mu P-\gamma P$。

七个原系数区间各宽至多 $10^{-31}$。原轨道上 $|U_S|\le12(1+\|Y\|)^8$，由前四个首一 Hermite 式及 $1/m<1$ 即可。令 $X=Z+W$ 为[同一 Stein 耦合](../stein/PROOF.md)，$Z=\beta e_0+G\sim\gamma$。输入矩保证 $E\|W\|^8\le1$，且 $E\|G\|^8\le105(\operatorname{tr} Q^{-1})^4<105\cdot4^4$。因此放大后所有区间误差之和不超过
$$
 7\cdot10^{-25}\cdot12\cdot3^7(2+105\cdot4^4)<10^{-14}.
$$

## 2　把每阶位移保留成同一个张量

置 $J_j=\nabla^j P(Z)/j!$，用正负 Fourier 腿表示实场欧氏内积。有限 Taylor 恒等式给
$$
 \mu P-\gamma P=\sum_{j=1}^{10}E\,J_j[W^{\otimes j}].
$$
选择偶数 $j<p\le\min(2j,14)$，写 $u=p/(p-j)\ge2$。以 I 表示 j 个**有序**位移指标，$W_I=\prod_{i\in I}W_i$。对每个 I 选正权 $D_I$，逐场 Cauchy 和概率 Hölder 给
$$
 |E\,J_j[W^{\otimes j}]|
 \le \left(\sum_I\sum_d (u-1)^d\,
     \frac{E_\gamma|(J_{j,I})_d|^2}{D_I}\right)^{1/2}
 \left(E(\sum_I D_I |W_I|^2)^{p/(2j)}\right)^{j/p}.                 \tag{1}
$$
下标 d 表示高斯 Wick 阶。第一因子使用 $L^{u/2}$ 三角不等式与高斯超收缩。具体地，令标准高斯 OU 算子 $P_t^0$ 作用到每个实系数，$\exp(2t)=u-1$。对 $q(t)=1+\exp(2t)$，微分 $\log\|P_t^0 f\|_{q(t)}$，用 $\operatorname{Ent}_\gamma h^2\le2\gamma|\nabla h|^2$ 于 $h=|P_t^0 f|^{q(t)/2}$，梯度项因 $q'=2(q-1)$ 抵消，导数非正。令 f 为第 d 阶乘 $\exp(td)$ 后各阶相加，再用 Wick 正交。复数情形对实虚部平方使用同一三角不等式。以上不要求 W 独立于 G。

设 $S$ 的重数为 $m_i(S)$，轨道大小为 $o_S$。方差权
$$
 w_S=\frac{\prod_i m_i(S)!}{o_S\prod_{i\in S}q_i}.
$$
对任意置换及立方群不变的位移指标分类，将 $E_\gamma|(J_{j,I})_d|^2$ 按类累加的办法如下。对每个 $|S|=j+d$，从同一个代表选择 j 条有标签的腿，不计选择顺序。每一次选择 I 都向相应类增加
$$
 \frac{t_S^2 w_S}{j!}\prod_{i\in I}q_i .                            \tag{2}
$$
固定有序 I 后余下的 Wick 多重集可唯一恢复原项，故没有遗漏交叉积。若移走 $n_i$ 条 i 腿，求导给 $\prod_i m_i!/(m_i-n_i)!$，剩余方差包含 $\prod_i(m_i-n_i)!$，有序槽共有 $j!/\prod_i n_i!$ 种。加上两个导数分母恰得 (2) 乘 $\prod_i\binom{m_i}{n_i}$，即有标签选择的次数。

## 3　只按实际可能的共轭分配付费

这是对 (1) 的第一处加强。对 I 的 b 个非零动量逐个变号，记录所有 $2^b$ 次变号后的动量和所处的立方轨道，保留重复。令 $\sigma$ 是这个完整直方图与非零壳多重集的合并标签，$\ell$ 为当前动量和的轨道。记 $p_{\sigma\ell}$ 为直方图内的对应频率。对固定 j、p，按 (2) 求出
$$
 M_{\sigma\ell}=\sum_{I\in(\sigma,\ell)}\sum_d
          \left(\frac j{p-j}\right)^d E_\gamma|(J_{j,I})_d|^2 .
$$
原场为实场，$|W_{-k}|=|W_k|$ 逐条成立。取 $D_I=D_\sigma h_{\sigma\ell}$，其中 $h>0$ 且 $\sum_\ell p_{\sigma\ell} h_{\sigma\ell}=1$。变号只是有序槽集合上的置换，因此
$$
 \sum_I D_I |W_I|^2=\sum_I D_\sigma |W_I|^2 .
$$
没有假定位移方向随机独立。对 h 优化第一因子，取 $h_{\sigma\ell}\propto\sqrt{M_{\sigma\ell}/p_{\sigma\ell}}$，零质量处由正数取极限，得到第一因子平方上界
$$
 \sum_\sigma \frac{(\sum_\ell\sqrt{p_{\sigma\ell}M_{\sigma\ell}})^2}{D_\sigma}.       \tag{3}
$$
只有完全相同的直方图与壳多重集才共用 h。正负槽相消造成某些和出现多次时仍按出现次数计算频率。

## 4　多个位移腿共享梯度预算

置 $s=\|W\|,\ w=\|W_\perp\|,\ T=\langle W,KW\rangle$，$x=w^2/s^2,\ y=T/w^2$，分母为零时可取 $x=0,y=9$。沿 [free_mean 输入](../free_mean/inputs.py) 在[同一角向约束](../strong_angular/PROOF.md)上取上端
$$
 Es^p\le S_p^p,\quad Es^p x^k\le M_{pk},\quad Es^p x^k y\le G_{pk},\qquad
 E[s^p/A+s^p xy/B]\le1 .
$$
记 $r=\sum_{i\in I}K_i,\ \alpha_k=\binom b k/\binom j k$。下面每一列都可取作 $D_\sigma$，也可任意非负归一混合，只要求最终每个需要的 $D_\sigma$ 为正。
$$
 S_p^{-p},\qquad
 \frac{\alpha_k}{M_{pk}},\quad \frac{\alpha_k r}{\max(1,b)G_{pk}}
 \ (1\le k\le p/2),\qquad \frac1A+\frac r{jB}.                       \tag{4}
$$
证明时，逐场把 $|W_i|^2/s^2$ 看作槽权，令 $\overline D=\sum_I D_\sigma |W_I|^2/s^{2j}$。按此乘积权求和，恰有 $\alpha_k$ 的平均为 $x^k$，$\alpha_k r/\max(1,b)$ 的平均为 $x^k y$。这是代数求和，重复槽保留，不需要物理模式独立。于是 $E s^p\overline D\le1$，由 Hölder，
$$
 \left(E(\sum_I D_I |W_I|^2)^{p/(2j)}\right)^{2j/p}
 \le (Es^p)^{2j/p-1} E s^p \overline D\le S_p^{2j-p}.
$$
乘 (3) 再开根即为该阶绝对上端。对 j 从 1 至 10 逐一求和，所有升阶项均已支付。[planes.json](planes.json) 给每阶的 p 与按 (4) 从 0 起编号的整数权，核验时除以权重总和。最终只有第 3、4、5 阶使用多列混合。

## 5　整数核验和范围

[sign.py](sign.py) 在 (2) 中对 $10^{35}t_S^2 w_S$ 向上取整，用 $500q_i$ 处理被移走的槽。每个 $\sqrt{p_{\sigma\ell}M_{\sigma\ell}}$ 的有理公分母可提到求和外，其余平方根用整数平方根上取整。具体地，在固定 $j,p,\sigma$ 下把
$2^b (p-j)^{10}500^j j!10^{35}$ 作为根内公分母。正项累加及乘上 (4) 的倒数之后，在 $10^{-23}$ 格向上取根。动量和按基数 64 的有符号三位编码，最多 7 个非零槽，每坐标绝对值最多 21，解码无歧义。直方图标签每坐标以基数 32 编码。所有试探系数均从十进制字符串读为有理数。中心另用完全配对计算交叉核对。

根目录复算主结果用下列命令，结果对照 [joint.json](joint.json)。

~~~powershell
python -B -X utf8 goal03_dynamic/a_tri/joint.py
~~~

可选的浮点参数提议命令为 [probe.py](probe.py) 与 joint.py --propose，分别对应 more.json 与 planes.json。其收敛性不影响任何证明。另有三类诊断。

* [check.py](check.py) 用 controls.json 的五个组合，在[旧余量](../zero_bridge/physical.json)下比较拆分各零槽数量与仅用一条支持线的价格。前者固定 g 条零腿、b 条非零腿。同式 (2) 将分母 $j!$ 换为 $g!b!$ 以包含槽排列，非零腿权可取 $\prod K_i^\theta$ 或 $\sum K_i/b$。对应 $|W_0|^g$ 之外的位移因子分别至多 $w^{b(1-\theta)}T^{b\theta/2}$ 或 $w^{b-1}\sqrt T$，由幂凹性和 (4) 的平均公式得出，代入 [angles](../strong_angular/angles.py)。$p=j$ 只用于导数为常数的项。[checked.json](checked.json) 不作最终上端的输入。
* [share.py](share.py) 比较不作共轭重排而只用 (4) 的结果，其 planes 函数同时给主程序提供约束表。
* 单独运行 sign.py 可复核 [signed.json](signed.json) 的全部 12 次子集与全体比较，采用单条支持线和 [gram_tail](../gram_tail/checked.json) 的余量。四项 $T_1,T_2,H_0,H_4$ 合计可保留 $+.1081583$。不同子集的价格不可相加。七项同时采用 (3) 与 (4)，最终误差从 $6.157440$ 收紧至 $6.041076$ 以内，七项贡献下端为 $-6.556345$ 以上。

本次无抽样或新轨迹，无确认集访问。所有不等式继承位移矩和静态系数的条件，(2) 的高斯积分只用于比较耦合。没有将 $\gamma$ 视为物理边缘，也没有引入时间步近似。初态与时间步误差由其他模块处理，重开条件与 Gate D 不变。
