# 用真实生成元逐轮消去稳态密度最敏感的方向

在三维连续稳态，若相对密度的高斯梯度能量小于 **3491.06385221**，原先 80 个同刻投影不会吃完已有的正余量。这里给出**单侧充分条件**。物理稳态是否满足该条件仍需另证。

## 一　同一稳态量的不同表示

沿用 [cubic_control 第 1 节](../cubic_control/PROOF.md)。在 $10^{-6}$ 单位，令
$$
 P=10^6\sum_{H\in\mathcal I}c_H U_H,\qquad
 R=P+\sum_{H\in\mathcal C}x_H\mathcal L U_H .
$$
$\mathcal I$ 是 [T1、T2、H0 到 H4](../static_bridge/cert.json) 和 [73 个额外项](../cubic_mean/extra.json)，H3、H4 已有标签的行不重复加入。$\mathcal L=\Delta+B\cdot\nabla$ 是原三维相互作用生成元。$Y=X-.824 e_0$，$q_i=2.974+9|i|^2$，$Q=\operatorname{diag}(q_i)$，$\gamma=N(.824e_0,Q^{-1})$。$U_H$ 是动量多重集 H 所对应的 Wick 单项取所有不同立方像的算术平均。$U_\emptyset=1$。令
$$
 A=-\Delta+QY\cdot\nabla,\qquad
 \lambda_H=\sum_{i\in H}q_i,\qquad w_H=\frac{\prod_i m_i(H)!}{|[H]|\prod_{i\in H}q_i} .
$$
$m_i$ 为重数，$|[H]|$ 为轨道大小。反号属于立方群，故实场上共轭落在同一轨道。Wick 配对给 $\gamma U_HU_K=1_{H=K}w_H$，另有 $AU_H=\lambda_H U_H$。按 [density_form 第 1 节](../density_form/PROOF.md) 的尾界，$r=d\mu/d\gamma$ 及其梯度具有加任意多项式后所需的可积性，截断极限给 $\mu\mathcal L U_H=0$。因此 $\mu R=\mu P$，所有新增控制都作用于同一物理边缘。

写 $R=\sum_H t_H U_H$，$Z=\gamma r^2$，$ZI=\gamma|\nabla r|^2$。用 $A^{-1}$ 只作用于非常数项，得到
$$
 \mu P-t_\emptyset
 =\gamma\,\nabla r\cdot\nabla A^{-1}(R-t_\emptyset),\qquad
 |\mu P-t_\emptyset|\le\sqrt{ZI}\,N,\qquad
 N^2=\sum_{H\ne\emptyset}t_H^2\,w_H/\lambda_H .                 \tag{1}
$$
式 (1) 的 $ZI$ 也可换成 $\sum_{H\in\mathcal J}\lambda_H|\gamma(rU_H)|^2/w_H$，只在所有实际产生的非常数轨道 $\mathcal J$ 上求和。这由正交投影和 Cauchy 直接得到。不需要投影外的密度矩。由 [原账本](../signed_caps/checked.json) 中 additional 的 72 行，已知部分下端取 $\delta=9.08986377087518796$。若 $t_0^-\le t_\emptyset$，$N^+\ge N$，且 $\delta+t_0^->0$，则
$$
 ZI<\left(\frac{\delta+t_0^-}{N^+}\right)^2
 \quad\Longrightarrow\quad\delta+\mu P>0 .                      \tag{2}
$$

## 二　选择方向与重建全部升降阶项

在 [旧 102 维提议](../density_flow/directions.json) 的 current 行上，先将目标与各 $\mathcal L U_H$ 保持符号合并。比较 OU 部分的对角为 $-\lambda_H$，故对当前贡献 $t_H^2 w_H/\lambda_H$ 大且尚未用作控制的方向，试取 $x_H=t_H/\lambda_H$。将其舍到 $1/U$ 网格，$U=10^{25}$。第一批 [choose.py](choose.py) 取 240 个方向，得到 [extra.json](extra.json)。保留已有系数，[more.py](more.py) 在新残差上再取 440 个方向，得到 [more.json](more.json)。每条记录依次为规范动量字节串的十六进制表示和整数 $Ux_H$。用于排序的浮点分数只影响选择。证书不依赖排序正确、方向最优或对角近似成立。

对每个被选方向，按 [lift.py](../cubic_control/lift.py) 取完整的 $\mathcal L U_H$。求导拿掉一槽 a，余槽中标记子集 C 与新力腿缩并。未缩并的新腿 V 满足 $\sum V=a+\sum C$，$n=|V|+|C|\le3$。加到剩余旧槽与 V 对应的轨道系数为
$$
 b_n(-C,V)\frac{n!}{\prod_i m_i(V)!}\prod_{i\in C}q_i^{-1}.
$$
有序漂移核 $b_n$ 与原 [102 维推导](../cubic_control/PROOF.md) 相同，另加 $-\lambda_H U_H$。任意长度的旧词均只在求导槽与最多三个缩并槽上定位新动量。64 进制的每轴中间绝对值最多 $3(4+2)=18$，严格小于 32，故增长词长不改变动量求解。列公分母仍可取 $B_*=3000\,\operatorname{lcm}(500q_i)^3\operatorname{den}(b_0)\operatorname{den}(b_1)$。作范数时逐轨道重算 $\prod_{i\in H}(500q_i)$，没有沿用旧十次分母。最高输出次数随控制最高次数增加两次。

## 三　数值包络

原系数左端乘 $10^6U$ 后恰为整数，区间宽度乘该因子后至多为 20。每列相同轨道在列内精确归并，随后只对该列一次向下整除，即取
$$
 z_H=10^6U c_H^-+\sum_K\left\lfloor
 (Ux_K)\,(B_*[\mathcal L U_K]_H)/B_*
 \right\rfloor ,
$$
缺少的原行置零。$n_c$ 列时取 $e=n_c+20$，逐轨道有 $0\le Ut_H-z_H\le e$。常数无原行，其误差上端改为 $n_c$。令 $u_H=(|z_H|+e)/U$。程序逐项把 $u_H^2w_H/\lambda_H$ 与 $u_H^2 w_H$ 向上舍入到 $10^{-46}$ 再分别累加，开平方时向上舍入到 $10^{-23}$。后者给 $M=\|R-\gamma R\|_{2,\gamma}$。式 (2) 的右端以有理数计算，再向下舍入。第一批 [check.py](check.py) 直接使用整数表，第二批 [extend.py](extend.py) 按完整字节串分桶，定宽 14 字节的词尾只补 255，合法动量字节至多 122。每个有符号系数在写 16 字节时强制检查可表示性。哈希碰撞只会使两行进入同一桶，桶内仍按完整字节串合并。整除向下适用于任意正负数。所有实际生成的非常数项均计入了平方和。

## 四　重配系数与其他充分条件

第二批后控制空间固定为 782 维。对所有列 $[\mathcal L U_H,P]$ 删除常数行得到矩阵 B，由 $\operatorname{diag}(w_H/\lambda_H)$ 加权得 Gram 矩阵 G。令 d 为各列常数，末列加 $\delta$。用 [fit.py](fit.py) 取 $G^{-1}d$ 后以末项归一化，得到 [fitted.json](fitted.json) 的提议。其动机是最大化 $(d^\top v)^2/(v^\top G v)$。浮点求解仅选取参数，最终 [refit.py](refit.py) 用整数重新构造全部列，不读取浮点 Gram。这里未证明极值最优。782 维两组方案都逐列用完全缩并式核对常数，四次以上的词没有常数项。

另取 [density_tilt 第 2 节](../density_tilt/PROOF.md) 的响应势 $F=2A^{-1}V$，$V=\delta_\gamma(B_{\rm drift}+QY)/2$。以 $f_n(H)$ 表示其有序 Wick 系数。只需 $1\le n\le4$ 的项，因 Wick 重数和轨道大小相消，
$$
 \gamma FR\ge k^-=\sum_{1\le |H|\le4}\frac{z_H v_H-e|v_H|}{U},
 \qquad v_H=\frac{|H|!\, f_{|H|}(H)}{\prod_{i\in H}q_i}.
$$
记 $a=.74,\ g=r-1-aF$。若只对该 g 可证 $\gamma Vg^2\le\eta\mathcal E(g)$，则上游 [一次响应余项](../density_form/PROOF.md) 给 $(1-\eta)\sqrt{\mathcal E(g)}\le\sqrt{F_a}$，其中 $F_a<.566994621283$。式 (1) 换用 g 得另一条件
$$
 \eta<1-\frac{N^+\sqrt{F_a}}{\delta+t_0^-+ak^-},                  \tag{3}
$$
程序使用 $F_a$ 的精细上端并检验分母为正。式 (3) 没有假定全空间存在统一形式界。

若另有 [谱约束](../spectral_gap/consequence.py) $Z\le C+ZI/R_*$，设 $I=\gamma|\nabla r|^2/Z$。则对式 (2) 的任意阈值下端 T，有
$$
 I<\frac{T}{C+T/R_*}\quad\Longrightarrow\quad ZI\le\frac{CI}{1-I/R_*}<T.
$$
对照只用 $M^+$ 时，$\sqrt{Z-1}<(\delta+t_0^-)/M^+$ 也充分。[consequence.py](consequence.py) 直接读取各回执的十进制保守端点重算这两种条件。

## 五　定量结果及复算

每行都针对同一组 80 个方向，不能把各行相加。下表的 $t_0^-$、$N^+$、T 均向保守一侧截取。

|控制数及提议|中心下端|负一阶范数上端|式 (2) 的 T|
|---|---:|---:|---:|
|[原 102](../density_flow/threshold.json)|−.485653980|.399400425|464.09291|
|[342，第一批](checked.json)|−.471770089|.223903118|1481.50165|
|[782，第二批](extended.json)|−.461735678|.193003676|1998.49012|
|[782，重配](refitted.json)|−.489145069|.145564626|3491.06385|

重配后按 [回执](refitted.json) 的完整保守端点有
$$
 \delta+\mu P\ge8.60071870232589029041137
 -0.14556462557923582833407\sqrt{ZI}.
$$
全部 2,153,784 个非常数输出轨道最高为十三次。第八、十次分别贡献约 .0053854、.0094972 到 $N^2$，二者合占约 70%。同一方案 $M\le2.074995511$，$\gamma FR\ge.00775072549$。因此下列条件分别足够。

* $\sqrt{Z-1}<4.14493364345$。
* 按 [谱约束](../spectral_gap/higher.json) $R_*=109,C=1.013$，有 $I<105.65819325608$。
* 对式 (3) 的 g 有 $\eta<.98726435182$。

各条件都尚待独立证明。[consequence.json](consequence.json) 另列 $R_*=90$ 时的条件。根目录执行

~~~powershell
python -B -X utf8 goal03_dynamic/density_select/verify.py
python -B -X utf8 goal03_dynamic/density_select/verify.py --full
~~~

首行验证重配及谱推论，第二行还复查两批中间证书。无需重解浮点问题。全部操作为静态多项式与已有证书的确定性计算，未增加抽样或轨迹。生成元所生高阶多项式按原模型完整收费。输入系数及数值舍入误差由第 3 节包络，80 个投影外的余项仍各需证明。原数据的抽样、截断、初态与时间步误差没有由此收紧，Gate D 与三维临界标度均未判定。
