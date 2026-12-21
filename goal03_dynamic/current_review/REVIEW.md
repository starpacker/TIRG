# 对联立流速估计的独立意见

[四个模块](../current_cv/PROOF.md)的算子、符号和计费通过复核。全场 $V\le1.188406296180087$，连续稳态相机 KL 上端为 A 的 $.014144776884552$ 和 B 的 $.014029309508890$ nat。以上沿用共同耦合及输入误差条件，不能从两上端推断 KL 排序或临界指数。

**控制多项式。** 在 $Y=X-.824e_0$ 上直接用普通多项式写 B。零阶是 $-\beta-\beta^3/6$，一次系数为 $-1-K_i-\beta^2/2$，二次核为 $-.18\,i\cdot j-\beta/2$，三次核为 $-1/6$。将 $b B_0+2\sum_i a_i(1+Y_{-i}B_i)$ 对每个有序排列展开后，再把全部不共用指标的共轭配对正规序。用[独立的 U 投影与乘积](../hodge_review/REVIEW.md)加入 $\sum_i w_i|U_i|^2$，三种权重每种 847 行均落在原向外舍入区间，常数完全相等。二阶漂移在一次项留下 $-2\beta S$，三阶漂移在二次项留下 $-S$。相机权遵循[前次审查](../hodge_review/SENSOR.md)，只需全场 $\mu\langle v,U\rangle=V$。

**三腿分配。** 对每个轨道单成员系数 c，位移单槽 i、双槽 j,k 及高斯腿 g 的有序张量系数为 $c\prod n_l!/6$，另乘 $3\theta_i$。在任意固定 g 下，收缩中的三条位移同为 W，故置换单槽取平均后这个倍率为一。重复标签也成立。独立程序逐个不同有序排列求平方和，得到左右动量桶上端与原表相容。全场三位移项上端 $.013019391366271904$。

**不交换矩阵。** 写实高斯矩阵 $A=\sum g_iB_i,\ L=AA^\top,\ R=A^\top A$。高斯分部中对于 $u=0,\ldots,n-2$、$v=n-2-u$ 的交换项
$\operatorname{tr}(B_i A^\top L^u B_i A^\top L^v)$，
将 $L^{v/2}B_i A^\top L^{u/2}$ 和 $L^{u/2}B_i A^\top L^{v/2}$ 配对。Frobenius Cauchy 给上端
$\tfrac12\operatorname{tr}(B_i R^{u+1}B_i^\top L^v+B_i R^{v+1}B_i^\top L^u)$。对 u 求和正是分部的另一支。每个非负迹在左右奇异基中按 $|(B_i)_{ab}|^2$ 做 Hölder，得 [traces.py](../current_cv/traces.py) 的递推。全过程无需矩阵交换。对 $\rho^{2-1/r}s^{1+1/r}$ 用 $2r/(2r-1)$ 阶 Hölder，再插值 $R_2,R_4$，得到 $R_2^{r-2}R_4^{r+1}$ 在 $2r$ 次根下。

**共同耗散。** 令 $\tau=E\langle W,KW\rangle$。将 D 换为 $D-r_0K$ 意味着平移前的耗散不等式右侧减去 $r_0\tau$。平移及 J 配方后左侧多出 $r_0\tau/(2t)$。故取 $t=r_0/(2H_1)$ 恰好抵消对全部迁移高阶费用的归一化切线斜率 $H_1$，没有重复使用某次耗散。切线各分项中 $R_2$ 对应的幂为 $1,1/2,1/2,1/2,3/8,0$。混合项的常数、二次项、中心和残差分别按 $1,10^{12},10^6,10^6$ 还原。共同耦合的必要性见 [zero_static](../zero_static/PROOF.md)。

[程序](check_cv.py)独立重算上述普通多项式、全部 Wick 配对、定向矩阵桶与切线合并，逐行对照 control.build。混合项系数及其余高阶价格读取 [shift](../current_cv/shift.json)、[full](../current_cv/full.json) 和 [weighted](../current_cv/weighted.json)，这些部分审查公式与调用，未在本脚本中另作全量重算。输出见 [checked.json](checked.json)。复算不需要样本。

~~~text
python -B -X utf8 goal03_dynamic/current_review/check_cv.py
~~~
