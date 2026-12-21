# 原帧距下的方向预测强度已分离

**在原三维单盒的连续主动稳态，使用原三模、原传感器噪声和实际帧距 .004，B 单帧能预测的时间奇中心差均方至少是 A 的 1.457 倍。** 这是固定驱动和固定观测资源下两个通道的条件不等式。B 有闭合三角，A 最早的纯相位共振含四条腿，二者都保留方向信号。

令 \(Y=OX,\ C_t=Y_t+\eta_t\) 为三复模加噪读数，按实正交范数计算。任取五帧中的内帧为零点，
\[
 D_h=\frac{C_h-C_{-h}}{2h},\qquad
 \mathcal C_h=E|E[D_h\mid C_0]|^2
 =\sup_{E|w(C_0)|^2\le1}\{E[w(C_0)\cdot D_h]\}^2 .
\]
时间反序使响应变号，平方比较强度。这里优化的是从一帧出发的所有平方可积向量预测函数。两侧独立噪声在条件均值中消失，中间帧保留原校准。这个量是可见的反演奇响应，没有取零噪声或零时滞极限。它也不是全五帧路径 KL，不能据此排列 KL 或拟合临界指数。

|原相机|同一 h 下 \(\mathcal C_h\) 的条件证书|
|---|---:|
|A|\(4.35648\,10^{-9}\le\mathcal C_h\le .002199855\)|
|B|\(\mathcal C_h\ge .00320561435\)|

下端分别用[原四腿读出](../density_hidden_stein/REPORT.md)和[完全可见三角](../density_tri_velocity/PROOF.md)。本节给出 A 上端，关键是同时保留真实正反传播及其同刻抵消。比较区间见[数值表](lag.json)。全过程不生成轨迹。

## 1　真实正反扩散的有限时间恒等式

取[原比较律](../hodge_force/PROOF.md)的 \(y=X-.824e_0\)，\(q_i=9|i|^2+2.974,\ Q=\mathrm{diag}(q_i)\)，\(D=B_{\rm drift}+Qy\)，\(R_t\) 是相应 OU 半群，\(P_t^\pm\) 为真正的两向稳态半群，\(\pi=E_\mu[\cdot\mid Y]\)。沿用[二次分解](../density_hodge_product/REPORT.md)，
\[
 v=U-P+A_*,\qquad T_r=v-U,\quad A_*=T_r+P,\quad
 \|A_*\|_2\le r=.015918660718898639245 .
\]
P 是显式梯度。记 \(g=D-2U,\ f=g+2P\)。漂移为 \(-Qy+D\) 与 \(-Qy+f-2A_*\)。下文算子对输出分量逐一作用，O 将输出限制为原 A 三模含共轭。记 \(E_s=e^{-Qs}\)，
\[
 S_h=E[(Y_h-Y_{-h})/(2h)\mid Y_0],\qquad
 W=\frac{\pi O}{2h}\int_0^h E_{h-t}(P_t^+D-P_t^- f)\,dt-cY .
\]
c 是每对共轭上的实对角系数，下一节指定。真实变常数式给
\[
 S_h=W+cY+\frac{\pi O}{h}\int_0^h E_{h-t}P_t^- A_*\,dt .
\]
稳态和 c 对称使 \(E[S_h\cdot cY]=0\)，因为 \(Y_0\cdot cY_h\) 与 \(Y_{-h}\cdot cY_0\) 的期望相等。利用条件收缩、稳态收缩和有符号轴置换对称，三壳只各占一对，最大占率为 1/3。故
\[
 \sqrt{\mathcal C_h}\le\|S_h\|_2\le b+r/\sqrt3,\qquad b=\|W\|_2. \tag{1}
\]
此处给无噪中心帧上端，最后用 \(E[D_h\mid C_0]=E[S_h\mid C_0]\) 传给加噪条件预测。

对 \(P_t^+D,P_t^- f\) 各作一次 Duhamel 展开，以 \(R_tD,R_tf\) 为零阶项。积分余项是 \(P_u^\pm(B_\pm\cdot\nabla R_w)\)，\(u+w=t\)，\(B_+=D,\ B_-=f-2A_*\)。多项式的全阶矩和真得分二矩使正反向变常数式在一范成立。对 W 的测试可先截断，第四节给去截断所需可积性。没有把末段真实传播再作小时间截断。

## 2　同刻 OU 项中的隐藏场消去

记
\[
 \overline F_k=h^{-1}\int_0^h e^{-q_k(h-t)}R_tF_k\,dt .
\]
基项为 \(\pi O(\overline U-\overline P)-cY\)。对 k 行、输入多重集 I 的 Wick 核，乘子为
\[
 L(k,I)=\frac{e^{-q_k h}-e^{-\lambda_I h}}{h(\lambda_I-q_k)},\qquad \lambda_I=\sum_{i\in I}q_i .
\]
重合时取连续极限。[二次核](stencil.py)用完全齐次多项式交错和，[梯度核](signed.py)用两个指数的有理上下包络。逐项核实舍入误差不超过 \(2\,10^{-16}\)。因是对角乘子，两个场的平方误差在比较高斯下至多 \(2(2\,10^{-16})^2\gamma(|U|^2+|P|^2)\)。最高四阶的高斯超收缩再加密度半径，真实二范误差不超过 \(10^{-13}\)。

A 无可见三角，将[隐藏原像](../density_hidden_stein/REPORT.md)的每个 \(m_{ki}\) 乘对应二次核乘子，所得矩阵仍记 M。两种选择仅在两腿均隐藏时不同，weight=1 用原二形式系数 \(h(i,k)\)，weight=0 用对称分母系数。单隐藏腿时均由散度条件唯一确定。以下横线场代入已舍入的乘子。隐藏分部得
\[
 \pi O\overline U=\pi M(D-U)-\pi MT_r .
\]
从 \(M(D-U)-O\overline P\) 逐词合并后取其一阶核作为 \(cY\)。[定向实算](signed1.json)的剩余真实二范至多 .016679585，另一种[对照](signed0.json)为 .017371854。三壳按正负模平方相加，不把同一流的两项分开收费。

## 3　两段传播保留符号

记 \(A_+=D\cdot\nabla R_wD,\ A_-=g\cdot\nabla R_w g\)。展开的传播余项除共同权 \(E_{h-u-w}/(2h)\) 和外投影外，精确等于
\[
 P_u^+ A_+ -P_u^- A_-
 -2 P_u^-\{P\cdot\nabla R_w f+g\cdot\nabla R_w P\}
 +2P_u^-(A_*\cdot\nabla R_w f). \tag{2}
\]
在第一行差中先取 \(P_u^-(A_+-A_-)\)，另加 \((P_u^+-P_u^-)A_+\)，也可反向处理。因 \(D-g=2U\) 为二次，同刻差中全部五阶核精确消去。[八格核](../density_odd_force/PROOF.md)算同刻项，[末态条件方向后验](../density_odd_motion/PROOF.md)控制真实半群差。两段积分后正负壳总价从分开时的 .019638683 降至 .007391955 以内。

显式修正整体不超过
\[
 \frac h2\left[\|P\|_4\sup_w\|\nabla OR_w f\|_{4,\mathrm{HS}}
     +\|g\|_4\sup_w\|\nabla OR_w P\|_{4,\mathrm{HS}}\right]\le .004592199 .
\]
梯度对全部 123 个实方向。取 \(\|g\|_4\le\|D-U\|_4+\|U\|_4\)，后者由 \(\mu(|U|^2-m)^2\) 及 \(\mu|U|^2\) 恢复，\(m=\gamma|U|^2\)。出现 m 的上包时用 \(2m\,\mathrm{upper}(\mu|U|^2)-m^2\) 在该区间单调。梯度初表曾在同壳重复腿的多重集上复用错误的占数因子。此版本已逐个余词修正，[导数矩](../density_gradient_cost/checked.json)与 69217 个词的独立检验均采用修正版。

## 4　粗余项只用二阶矩

[计算程序](lag.py)先以三角不等式得 \(w_4\ge\|W\|_4\)，取 \((\|OD\|_4+\|Og\|_4)/2+\|OP\|_4+\|cY\|_4\)，其上端为 1.635935。前两项来自[单模矩表](../density_history_filter/moments.json)，P 用[定向表](center.json)。单模的 \(\mu |Y_i|^4\le(2+\sigma\sqrt{20})/q_i^2\)。设 \(L_M=\|M\|_{\rm HS}^2,\ L_G=\|\nabla OR_w f\|_{\rm HS}^2\)。对 W 作测试，(2) 最后一项将传播转给 \(P_u^+E_{h-u-w}W\)，其二、四范仍不超过 b、\(w_4\)。对任一这类测试 V，
\[
 \mu L|V|^2\le l b^2+w_4^2\|(L-l)_+\|_2.
\]
故令 \(b_0\) 为显式三笔及舍入费之和，若 \(b>0\)，
\[
 b\le b_0+\|T_r\|_2\sqrt{l_M+w_4^2 d_M/b^2}
       +\frac{hr}{2}\sqrt{l_G+w_4^2 d_G/b^2},\qquad
 d_i\ge\|(L_i-l_i)_+\|_2 . \tag{3}
\]
\(\|T_r\|_2\) 取旧余速上端与 \(\|P\|_2+r\) 中较小者。若 \(b<b_0\) 已足够，否则可安全将右侧 b 换为 \(b_0\)。特别地，未假设粗余速乘多项式有已知二范。

M 的尾用独立指数比较，如[同刻分部](../density_hidden_stein/REPORT.md)。G 的尾用[导数矩](../density_gradient_cost/gradient.py)所得 \(\gamma L_G^p\) 上端，壳合并前对平方取 p 范三角。对 \(j=2,4,\ p\ge j\) 有
\[
 \gamma(L_G-l)_+^j\le\frac{j^j(p-j)^{p-j}}{p^p l^{p-j}}\gamma L_G^p ,
\]
按 \(0^0=1\) 解释。每阶独立取 \(p\le32\) 中最小，再用 \(\gamma(L_G-l)_+^2+\sigma\sqrt{\gamma(L_G-l)_+^4}\) 的可算上端作为 \(d_G^2\)。上界在整个 w 区间一致。

|weight=1 的二范费用|上端|
|---|---:|
|同刻合并，含舍入|.016679585|
|两段同刻差及半群差|.007391955|
|显式梯度|.004592199|
|\(MT_r\)|.006686996|
|粗余速乘梯度|.002361228|
|b 合计|.037711961|
|式 (1) 末项|.009190644|

按未显示舍入值，\(\mathcal C_h(A)\le.002199854182\)。weight=0 对照也给 .002257337 以内。若单独丢掉第三节的同刻抵消，采用分方向的 .019638683 代价，这份上界无法保证分离。

[独立复核](../density_odd_audit/REPORT.md)重新枚举一至四阶的 69217 个词，核对两种选择中全部指数坐标和一次梯度。改用倾斜卷积密度上端、Markov 生存积分和单侧根式检验，得 A 上端 .002165902。此时 B/A 至少 1.480。参考两套完整数字，主结论仍按保守的第一张表。

## 5　适用范围及回放

无新抽样，使用原驱动 .02、原空间球和测量校准。继承平稳密度及上游算术前提。未截断真实传播。证明只用连续稳态的单一开发盒，Gibbs 启动、MH 时间步及多尺度临界校准仍未完成。五帧 KL 仍按[上一次联合证书](../density_hodge_product/REPORT.md)单列。确认保持封存，判定 INCONCLUSIVE。

在仓库根按链接的顺序先复算两级流分解、三角测试、正反力、末态后验和导数表。以下前四个输出分别对照 lag0、lag1、signed0、signed1 的 JSON。最后一条直接比对已存合账。

~~~powershell
python -B -X utf8 goal03_dynamic/density_odd_center/stencil.py 0
python -B -X utf8 goal03_dynamic/density_odd_center/stencil.py 1
python -B -X utf8 goal03_dynamic/density_odd_center/signed.py 0
python -B -X utf8 goal03_dynamic/density_odd_center/signed.py 1
python -B -X utf8 goal03_dynamic/density_odd_center/lag.py
~~~
