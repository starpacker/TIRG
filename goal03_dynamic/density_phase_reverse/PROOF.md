# 单腿 c 的最后一次真实传播

在原三维连续稳态，固定 \(h=.004\)，[单腿传递式](../density_phase_time/PROOF.md) 最后一行双积分的绝对值至多 \(9.743636\,10^{-9}\)。折合 \(J_c\) 为 **1.493230 微量**。同刻有符号修正仍应单独计算。本节没有更换相机、物理律或原 Σ 读出，也没有验证初始律、时间步或临界标度。

## 1　逆端点中的梯度余速

沿用 \(a=(1,0,0),c=(1,2,0),d=(-1,-1,0)\)，\(f=X_c,\ g=X_a X_d^2\)，OU 速率 \(\alpha=q_c,\ \beta=q_a+2q_d\)。设
\[
 \ell_f(W)=W_c,\qquad \ell_g(W)=W_a X_d^2+2W_d X_a X_d,\qquad
 F=\ell_f(D),\quad G=\ell_g(D).
\]
以下指数传播采用物理时间。\(P\) 为真实正向半群，R 为比较 OU 半群，
\(A_w=D\cdot\nabla R_w F,\ B_w=D\cdot\nabla R_w G\)。待积项为
\[
 \Re\,\mu\{G^-P_u A_w-F^-P_u B_w\}.
\]
令 \(v=U+T\)，其中 \(v=B_{\rm drift}-\nabla\log\mu\)，\(U=\delta_\gamma H\)。记 \(\xi=\iota_{D-U}H\)，此四次向量是[原余速中心](../density_multiplier_t/PROOF.md)中的 g，和此处标量观测 g 不同。由梯度与平稳流正交及反对称二形式分部，
\[
 \mu T\cdot \xi=-\mu |T|^2,\qquad
 Z=2T+\xi,\quad
 \mu|Z|^2=\mu|\xi|^2
 \le\gamma|\xi|^2+\sigma\sqrt{\operatorname{Var}_\gamma|\xi|^2}
 \le\tau^2=.006197239411333028.
\]
使用[同一密度半径](../density_mark_center/mass_checked.json) \(\sigma=.4251917227372341\)。因 \(D^-=D-2v=D-2U+\xi-Z\)，逆端点准确写为
\[
 F^- = F_0+\ell_f(\xi)-\ell_f(Z),\qquad
 G^- = G_0+\ell_g(\xi)-\ell_g(Z),\qquad
 (F_0,G_0)=(\ell_f,\ell_g)(D-2U).
\]
这里没有给含 \(T_a X_d^2\) 的整体 \(G^-\) 单独断言真实二范。含 Z 的项对实际测试函数联合计价，只要求 Z 的二范。

## 2　显式四项

对逐个有向输出 V 用
\[
 \|V\|_{2,\mu}\le
 \left[\gamma|V|^2+\sigma\sqrt{\gamma|V|^4-(\gamma|V|^2)^2}\right]^{1/2}.
\]
[direct.py](direct.py) 用[原动量词](../density_phase_time/transfer.py)生成 \(D-2U\)，[center_poly.py](center_poly.py) 用[原核](../hodge_force/check.py)取 \(D-U\) 的收缩向量 \(\xi\)。原核的 raw 标记必须为假。每一额外实场 Fourier 腿 k 乘 Wick 词 H 时，除升阶外，另以 \(n_{-k}(H)/q_k\) 去掉一条反向腿。三壳 \(\gamma|\xi_i|^2\) 分别对照旧定向回执。

四顶点图用 [原分块公式](../density_multiplier_t/PROOF.md) 的固定输出版本。按合并的非白化 Wick 词系数 \(v_H\) 得质量 \(b_H=|v_H|^2\prod_i n_i!/\prod_{i\in H}q_i\)。直接相加给精确二阶矩。图计算时把各质量上舍入至 \(10^{-29}\)，在 d 阶词 H 上对全部 r 槽子集枚举，每份带权 \(b_H/[d!\binom dr]\)，按子集动量 p 分箱为 \(B_{d,r}(p)\)。四个点的输出符号取 \(+,+,-,-\)。同符号顶点间收缩 r 腿的 HS 范平方至多 \(\sum_p B_{i,r}(p)B_{j,r}(-p)\)，异号时第二因子用 p。总输出固定，已知外腿便能确定共享腿总动量，因此各块能以平方和组合。其余两点同样处理，对外腿做一次 Cauchy。逐图在三种完美匹配中取小，乘 \(\prod_i d_i!/\prod_{i<j}n_{ij}!\)。动量编码为 \(1024k_1+32k_2+k_3\)，即使六腿分箱也可用补集及固定输出还原。更一般地编码若合并不同 p，正质量的乘积和只增不减。

对两个主项另作[有符号整数四矩](exact.py)。合并词先白化，各系数舍至最近 \(10^{-9}\)。误差的高斯四范至多
\(\sum_d 3^{d/2}\sqrt{\sum_{|H|=d}\prod_i n_i!}/(2\,10^9)\)，由 Wick 正交及高斯超收缩得到。复值适用同一常数，可对实部虚部平方分项用二范三角。对舍入多项式与其共轭，按槽枚举两边相同的收缩子多重集 I，共轭侧的真实动量取反。每次乘以 \(\prod_i n_i(I)!\) 计所有匹配。剩余两词的有序合并由 [fourth.c](fourth.c) 完成。标签从 0 起，升序词 \(k_1,\ldots,k_d\) 采用 \(\sum_j\binom{k_j+j-1}j\) 无碰撞编号，各阶分别排序。有符号系数逐词合计后平方并乘占数阶乘。除以 \(10^{36}\) 得各阶质量。单乘积用 128 位并核准可写回有符号 64 位，每词归并至多 1400 万笔 64 位数，平方及总和均核准 128 位。回到四范再加舍入半径。下表均为上端。

|项|比较律二范|四顶点法真实二范|最终真实二范|
|---|---:|---:|---:|
|\(F_0\)|.182831|.247090|.238956|
|\(G_0\)|.057245|.130225|.109312|
|\(\ell_f(\xi)\)|.002586|.004377|.004377|
|\(\ell_g(\xi)\)|.001256|.003385|.003385|

## 3　不用余速的高阶矩

记[前向八格](../density_phase_force/checked.json)的 \(A_2,A_4,B_2\) 分别为 \(\|A_w\|_{2,\mu},\|A_w\|_{4,\mu},\|B_w\|_{2,\mu}\) 上端。平稳性和 Jensen 使相应 \(P_u\) 传播后仍可使用。Z 在三壳各有 6、12、24 个有向槽，立方对称性给 \(6\mu|Z_a|^2+12\mu|Z_d|^2+24\mu|Z_c|^2\le\tau^2\)。故两逆端点共用
\[
 \left|\mu\{\ell_g(Z)P_u A_w-\ell_f(Z)P_u B_w\}\right|
 \le \tau\sqrt{\mu W |P_u A_w|^2+B_2^2/24},\quad
 W=|X_d|^4/6+|X_a X_d|^2/3.
\]
对任意 \(b\ge0\)，根号内第一项至多
\[
 bA_2^2+A_4^2\sqrt{\gamma(W-b)_+^2+
 \sigma\sqrt{\gamma(W-b)_+^4}}.
\]
这里先把 W 在初始时刻截分，传播的是正向条件预测。没有把初态和末态误认独立。

在比较律下 \(q_d|X_d|^2,q_a|X_a|^2\) 为独立单位指数，其和 R 的密度为 \(r e^{-r}\)，第一项占比 t 为独立均匀分布。故 \(W=R^2\rho(t)\)，
\(\rho(t)=t^2/(6q_d^2)+t(1-t)/(3q_a q_d)\)。取 \(b=r_0^2\max\rho\)，确定性比较 \(r_0=j/4,\ 20\le j<70\)。将 t 均分 24 格，对各格用最大值 \(p_0\) 和 \(x\le\sqrt{b/p_0}\) 的下舍入值。则
\[
 E_\gamma[(W-b)_+^m\mid t]\le p_0^m e^{-x}
 \sum_{j=0}^m\binom mj(2x)^{m-j}(m+j)!(m+j+1+x),
 \qquad m=2,4 .
\]
这是平移 Gamma 尾积分所得。指数用正 Taylor 部分和倒数上包。因此格内总费用为上式共享余速费加
\(A_2(\|G_0\|_2+\|\ell_g(\xi)\|_2)+B_2(\|F_0\|_2+\|\ell_f(\xi)\|_2)\)，均为真实二范。

## 4　积分与核验

[paired.py](paired.py) 对每一 w 格 \([l,r]\) 乘权 \(J(h-l)-J(h-r)\)，其中
\[
 J(t)=\int_0^t(t-s)K(s)ds,\qquad
 K(s)=\frac{e^{-\alpha s}-e^{-\beta s}}{\beta-\alpha}.
\]
指数以相邻 21、22 阶 Taylor 部分和夹住。[最终回执](checked.json) 按 \(10^6/(2K(h))\) 换算，两个显式主项分别 .854858、.471722，显式中心 .030264，余速球 .136388。总价按未舍入值合成。除 h 的总价为 \(2.435909\,10^{-6}\)。早期前向试算漏了二次系数分母的统一处理，已停用；first_rows.json 和 joint.json 仅为作废对照，未参与最终计算。

[verify.py](verify.py) 用普通多项式与 Wick 词双向替换独立核对小集合上的 0 至 10 阶有符号乘积。[audit.py](audit.py) 核对 884、2238 个前向源词、余速球常数、尾积分及八格卷积。根目录复算时保留断言，需支持 128 位整数的 C 编译器。脚本默认读取和比对已有回执。

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_reverse/direct.py
python -B -X utf8 goal03_dynamic/density_phase_reverse/exact.py
python -B -X utf8 goal03_dynamic/density_phase_reverse/center_poly.py
python -B -X utf8 goal03_dynamic/density_phase_reverse/paired.py
python -B -X utf8 goal03_dynamic/density_phase_reverse/verify.py
python -B -X utf8 goal03_dynamic/density_phase_reverse/audit.py
~~~
