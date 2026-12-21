# 真实稳态分部与高斯二范数的有限维限制

按 [同刻约化](PROOF.md)，任意多项式 $\psi$ 都允许用 $T_h+L\psi$ 代替 $T_h$，因为物理稳态满足 $\mu L\psi=0$。下文计算在一个 17 维函数空间内，这种无偏修正能否与对整条分布的高斯二范数比较配合，解决当前静态误差。即使允许高斯中心自由变化并把其余未计动态误差置零，这套估计仍不足以定号。真实 $\mu T_h$ 的符号未定。

## 1　准确限定估计族

把 $T_h$ 取实部并在立方群平均，再沿用同一记号。$\mu,\gamma$ 均不变。设 $U=T_h+L\psi$。考虑以下一种下界
$$
 \delta+\gamma U-\sigma\|U-\gamma U\|_{2,\gamma},
 \qquad \sigma\ge\|d\mu/d\gamma-1\|_{2,\gamma},\qquad
 \delta=0.919247048812473709\times10^{-6}.                             \tag{1}
$$
$\delta$ 是 [free_mean/account.json](../free_mean/account.json) 的已证曲率下端减六零模动态上端。其他未计动态项仅在本方法的费用测试中设为零。若密度差不在二范数内则 (1) 不能给有限误差。以下没有假定它有限。

设 Wick 单项式 $\Phi_S$ 由动量多重集 S 标记，$U_{[S]}$ 是在全部不同立方像上的等权平均。轨道包含全反号，故为实。不同轨道正交，同一轨道的方差为
$$
 w_S=\frac{\prod_i m_i(S)!}{|[S]|}\prod_{i\in S}q_i^{-1}.
$$
取下列 19 个非恒定轨道为投影 $\Pi$。

* $Y=Y_0$，全部 $\{k,-k\}$，包括 $k=0$。按绝对坐标升序标记。$K=81$ 的 003 与 122 分开。
* $T_j$ 为 $(a+d,c,d)$ 附加 j 条零模，$j=0,1,2$。
* $H_j$ 为 $(a,c,d,d)$ 附加 j 条零模，$j=0,\ldots,4$。

此处下标 j 均表示一整个 Wick 单项式，$T_j,H_j$ 仅为本节轨道标签。取 $\psi$ 为这些轨道中总次不超过六者的任意实线性组合，共 17 维。这样 $L\psi$ 仍不超过八次。不预先限定其高斯均值。

## 2　投影复算

[screen.py](screen.py) 与 [cert.py](cert.py) 使用同一组无抽样的 Wick 递推。前者以 50 位十进制评估，后者对每个运算使用外包。投影只需求目标槽的系数。在原有 [Wick 规则](PROOF.md) 上，从最终目标 T 反向越过一次 $Y_i$ 乘法时有两个前驱

$$
 T-\{i\}\ \ (i\in T),\qquad T+\{-i\}.
$$
第一者系数 1，第二者系数 $(m_{-i}(T)+1)/q_i$。对 E、M 两个曝光组依次操作。最后一次 D 的目标 R 只需按「从旧槽保留的多重集」索引，单次最多新生三腿。给定旧状态，枚举求导槽和与新核缩并的旧腿子集，再从这个索引匹配，按原有有序核乘缩并权。旧腿逐个标记，目标余集不重复计数。用反推的最后状态计算各段完整速率，先与各段的零时距相减，再除 $h^2$ 并减一次 $(1,1)$ 导数。两个动态插入有早早、早晚、晚晚三种位置。对一个动态插入及零动态插入则先在起始时刻形成 $P_1+\mathcal B P_0$ 的 Wick 系数，再用 $\mathcal B$，非空旧态除速率，空态去掉。

指数区间由 [gaussian.py](gaussian.py) 的 72 与 73 阶有理 Taylor 给出。定点分母 $10^{55}$，每次乘法用四端积的最小最大值向外取整，不用十进制筛查值定界。[cert.json](cert.json) 将投影系数向外写至 31 位小数。常数、$H_4$ 两项分开比对 [reduced](reduced.json) 和 [top](top.json)。记证书中 19 个左端点组成 t，真实系数为 $t+e$，由各区间宽度逐项支付有 $\|e\|_W<7.54\times10^{-32}$，$W=\operatorname{diag}(w_S)$。

几项投影的高斯范数如下，单位 $10^{-6}$。数字仅用于显示，后续证明读取完整区间。

| 轨道 | $H_0$ | $H_1$ | $T_0$ | $H_2$ | $T_1$ | 012 | $H_4$ | 19 维合计 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 范数 | 41.58 | 32.82 | 22.88 | 21.84 | 14.87 | 12.37 | 3.52 | 66.51 |

[stein.py](stein.py) 另估算了只对这 19 项的中心化投影作最小二乘，加上修正项 $L\psi$ 的所有投影外范数。若保留原中心，选得的控制将投影范数降至 $34.055$，另增加投影外范数 $2.413$。若中心可变，两项为 $8.914,3.174$，但高斯中心变成约 $-.493$。选得的控制及其γ中心在 [stein.json](stein.json)。这一步未估计 T 自身的投影外部分，不能报告为全体误差。下述否定结论不依赖求解器。

## 3　对任意控制的必要乘数上端

对 17 维基逐一完整计算 $L U_{[S]}$。由于 L 等变，先对一个代表做 Wick 展开，再向各项的立方轨道归并即可。同一轨道的所有系数相加得到平均基的系数。设 $A$ 为 $19\times17$ 投影矩阵，$g$ 为常数行转置，修正系数为 x。则
$$
 \Pi U\sim t+e+Ax,\qquad \gamma U=\gamma T_h+g^\top x .
$$
定义
$$
 M=A^\top W A,\quad y=-M^{-1}A^\top Wt,\quad
 r=t+Ay,\quad \rho=\|r\|_W,\quad v=g^\top M^{-1}g,\quad b=g^\top y.
$$
[dual.py](dual.py) 用有理消元、正主元和逐行回代校验，得 $A^\top Wr=0$。于是
$$
 \|U-\gamma U\|_{2,\gamma}\ge
 \sqrt{\rho^2+\|x-y\|_M^2}-\epsilon,\qquad \epsilon\ge\|e\|_W .
$$
允许中心自由变化时，右端不低于 $8.90988926\times10^{-6}$。保持高斯中心时 $g^\top x=0$，故 $\|x-y\|_M^2\ge b^2/v$，下端变为 $34.05453138\times10^{-6}$。所有未计算的 T 方向只会增加全范数。

设 $B=\delta+(\gamma T_h)_{\rm upper}+b$，$d=\|x-y\|_M$。因 $g^\top(x-y)\le\sqrt v\,d$，若 (1) 要严格为正，则
$$
 \sigma<\sup_{d\ge0}
 \frac{B+\sqrt v\,d}{\sqrt{\rho^2+d^2}-\epsilon}
 \le\frac{\sqrt{v+\max(B,0)^2/\rho^2}}{1-\epsilon/\rho}
 <.061863053.                                                        \tag{2}
$$
这是当前固定费用和函数族推出的必要条件。整数平方根在 $10^{-35}$ 网格上向外保护。给定 $\delta$ 改动时需按上式重算。

## 4　真实生成元的独立乘数下限

取下列固定三次多项式
$$
 f=U_{[0,0,0]}+7U_{[0,e_1,-e_1]}+8U_{[0,e_1+e_2,-e_1-e_2]} .
$$
三项都是按各自轨道取均值的 Wick 多项式。有限稳态矩给 $\mu Lf=0$。独立于 T 的系数，对完整 $Lf$ 用同一有理 Wick 作用计算，得到
$$
 |\gamma Lf|>.83934393677,\qquad
 \operatorname{Var}_\gamma(Lf)<84.060950552 .
$$
于是
$$
 \sigma\ge\frac{|(\gamma-\mu)Lf|}{\sqrt{\operatorname{Var}_\gamma(Lf)}}
 >.091546724 .
$$
与 (2) 矛盾。这一结论允许控制使高斯中心任意变化，也没有按 q 的最大值作粗化。它仅排除用 (1) 和上述 17 维族为当前剩余预算定号的做法。对特定方向的加权 Stein 约束、其他控制空间或跨静态动态项的直接有符号估计均未作否定判断。

## 复算

先复算 [同刻多项式](PROOF.md)，再从仓库根按顺序运行。第三条的浮点提议允许因求解器而不同，第四条不读取它。

~~~powershell
python -B -X utf8 goal03_dynamic/static_bridge/screen.py
python -B -X utf8 goal03_dynamic/static_bridge/cert.py
python -B -X utf8 goal03_dynamic/static_bridge/stein.py
python -B -X utf8 goal03_dynamic/static_bridge/dual.py
~~~

对应 [screen.json](screen.json)、[cert.json](cert.json)、[stein.json](stein.json)、[dual.json](dual.json)。没有新增轨迹、隐含初态替代或时间步近似。物理结论保持未定。
