# 隐藏场平移对可见历史的控制

在原连续三维稳态盒，隐藏初末场的 Cameron–Martin 平移给出两条精确投影公式。若把各隐藏方向、静态项和随机积分分开并按逐项高斯矩转移来估价，即使任意选择高斯散度原像且暂免余速和随机积分，A 的平均历史费用也至少为 .0259519，高于[现行上包](../density_hist_cov/joint.json) .0229253。这是特定估价方法的结构限制，**没有**给真实信息率、历史变化或相机 KL 的下界。

## 1　用同一个正向路径律表示两端

沿用[原定义](../density_history_filter/PROOF.md)。\(X\) 为真实平稳场，\(Y=X-.824e_0\)，\(dY=(-QY+D)dt+\sqrt2\,dW\)，\(O\) 投影到三对可见模。其余为隐藏模，\(q_i=2.974+9|i|^2\)。\(\gamma\) 是该 OU 比较律，\(r=d\mu/d\gamma\)，\(S=D-U_{\rm flow}\)，\(T_r=v-U_{\rm flow}\)，\(R=\nabla\log r=S-T_r\)。令 \(G_+=OD,\ G_-=O(D-2U_{\rm flow})\)。可见记录是 \(OX\)。在时长 t 的正向原路径上，用 \(\Pi_t^+\) 表示全记录条件期望减末态可见条件期望，用 \(\Pi_t^-\) 表示全记录条件期望减初态可见条件期望。后者把反向历史按原物理方向排列。所求历史是
\[
 \frac{1}{2T}\int_0^T
   \left(\|\Pi_t^+G_+(X_t)\|_2^2+
   \|\Pi_t^-(G_--2OT_r)(X_0)\|_2^2\right)dt,\qquad T=.016.
\]

固定符号并逐输出 k 选隐藏向量场 \(K_k\)，使
\[
 \delta_{\gamma,H} K_k= G_{\pm,k}-E_\gamma(G_{\pm,k}\mid OX),\qquad
 \delta_{\gamma,H}K=\sum_{i\in H}(q_iY_iK_i-\partial_{-i}K_i).
\]
这里用酉 Fourier 坐标，\(K_i\) 乘开出动量 i 的创造项，向量方向为 \(-i\)。实坐标推导后复线性延拓，共轭模都计入平方和。定义
\[
 M_i^-(t)=\frac1{\sqrt2}\int_0^t e^{-q_i s}\partial_{-i}D(X_s)\cdot dW_s,
 \quad
 M_i^+(t)=\frac1{\sqrt2}\int_0^t e^{-q_i(t-s)}\partial_{-i}D(X_s)\cdot dW_s .
\]
点积为实空间双线性的复延拓。以下两式的 \(K\) 分别为两侧所选的原像。
\[
 \Pi_t^-G_{-,k}(X_0)=\Pi_t^-\sum_i K_{ki}(X_0)
     [R_i(X_0)+M_i^-(t)], \tag{1}
\]
\[
 \Pi_t^+G_{+,k}(X_t)=\Pi_t^+\sum_i K_{ki}(X_t)
 \left[e^{-q_i t}R_i(X_0)+
  \int_0^t q_i e^{-q_i(t-s)}D_i(X_s)ds+M_i^+(t)\right]. \tag{2}
\]
这里条件差自动去掉纯可见词。特别地，(1) 的右端还要另扣反向目标的 \(2\Pi_t^-OT_r\)。

证明取实隐藏方向 i，路径平移 \(X_s\mapsto X_s+a\eta(s)e_i\)。可见记录保持不动，令 \(F\) 是它的有界柱函数。对 \(K_{ki}(X_u)F\) 分部，路径分数为
\[
 -\eta(0)\partial_i\log\mu(X_0)
 +\frac1{\sqrt2}\int_0^t(\dot\eta\,e_i-\eta\,\partial_iB(X_s))\cdot dW_s .
\]
严格地，平移后初始密度和漂移为 \(\mu(x-a\eta(0)e_i)\) 与 \(B(x-a\eta(s)e_i)+a\dot\eta(s)e_i\)。在有界球上停止可微的密度比即给该式。可先乘路径截断 \(\chi(\sup_s|X_s|/L)\)，支集在半径 \(2L\)，停止在 \(3L\)。截断平移的差商至多 \(C\|\eta\|_\infty/L\)，故先求主项极限再令 L 趋无穷，无需求极大值导数。分数的初值项有二矩，积分项由稳态多项式矩和等距有二矩，配合多项式 K 即可去截断。由有界柱测试延拓到可见条件期望。

取 \(u=0,\eta=e^{-q_i s}\) 时随机项为 \(-M_i^-\)。取 \(u=t,\eta=e^{-q_i(t-s)}\) 时为 \(\sqrt2q_i\int\eta\,dW_i-M_i^+\)。用 \(q_iY_i(t)\) 的变常数公式消去噪声，得到 (1)、(2)。符号对应 \(R_i=q_iY_i+\partial_{-i}\log\mu\)。这些等式先在可积意义下成立，下一节给出二矩。

## 2　直接真实上包

把 (2) 中的初始时间推到 \(-\infty\)，分部测试改用末态的任意紧支光滑函数并把其导数按末态 \(\mu\) 分部。由 \(e^{-q_i t}R_i\to0\) 于二范，得
\[
 R_i(X_0)= E\left[\int_{-\infty}^0q_i e^{q_i s}D_i(X_s)ds+
  \frac1{\sqrt2}\int_{-\infty}^0 e^{q_i s}\partial_{-i}D(X_s)\cdot dW_s
  \ \middle|\ X_0\right].
\]
对 (2) 本身也可取同一无限过去表示，保持原 \(F\) 只依赖最后 t 的可见记录，不扩大实际条件集合。对 \(M=\int u\,dW\) 用 Itô 得 \(dE|M|^4/ds\le6\sqrt{E|M|^4}\,\|u\|_4^2\)，故 \(\|M\|_4^2\le3\int\|u\|_4^2 ds\)。于是记 \(m_i=\|\partial_{-i}D\|_{4,\mu}/\sqrt{4q_i}\)，有
\[
 \|R_i\|_{4,\mu}\le\|D_i\|_{4,\mu}+\sqrt3 m_i .
\]
(2) 的无限过去右端逐方向付 \(\|K_{ki}\|_4(\|D_i\|_4+\sqrt3 m_i)\)。(1) 的 \(K(X_0)\) 可预测，用等距再加 \(\|K_{ki}\|_4m_i\)。输出平方后按正负波矢相加，反向真实目标另在总范上加 \(2\sqrt{\tau^2/3}\)，沿用[三壳余速界](../density_hist_cov/PROOF.md)。

[direct.py](direct.py) 用高斯隐藏 OU 的最小二范原像。设标准 Wick 基底中某个词 W 的系数绝对平方为 \(w_W\)，其隐藏子词 I 中动量 i 出现 \(n_i\) 次，\(L_I=\sum n_iq_i\)。该词对 \(\|K_{ki}\|_{2,\gamma}^2\) 贡献 \(w_W n_iq_i/L_I^2\)，阶数比 W 低一。每个场或导数按阶给出的平方范 \(c_j\)，由密度 Cauchy 及高斯超收缩得
\[
 \|P\|_{4,\mu}\le(1+\sigma^2)^{1/8}\sum_j 7^{j/2}\sqrt{c_j},
 \quad \sigma=.4251917227372341 .
\]
向量情形对分量平方和用 Minkowski。导数列对输出 a 的零、一、二次系数依次是原一次项（仅 \(a=i\)），原二次有序系数的两倍（余腿 \(a-i\)），以及 \(-1/2\)（余两腿和 \(a-i\)），列平方对 \(i\leftrightarrow-i\) 对称。以上是有效但很松的真实上限，[回执](bounds.json) 给 A 1939.579、B 1996.878。数百个方向和高斯高矩单独取范使其失去用途。

## 3　与具体上包实现无关的分项障碍

只考察如下价格类。对每个复输出各隐藏方向先分开取三角与乘积 Hölder，再把因子转到不小于它自己高斯二范的价格。静态 \(R=S-T_r\) 也分项。**并未假定**真实二范大于高斯二范。用[原漂移核](../density_phase_time/transfer.py) 在十个动量轨道逐一核验 \(d_i=\gamma|D_i|^2\ge s_i=\gamma|S_i|^2>0\)。均匀模恢复常数 \(e_0\)。所以 (2) 即使只算静态 S 和漂移积分的分项成本，也有
\(e^{-q_i t}\sqrt{s_i}+(1-e^{-q_i t})\sqrt{d_i}\ge\sqrt{s_i}\)。(1) 直接有相同门槛。这也覆盖以无限过去形式支付 (2) 的方法。

设 \(a_i=\gamma|K_{ki}|^2\)，单个输出的价格平方至少为
\[
 (\sum_i\sqrt{s_i a_i})^2=\inf_{\lambda_i>0,\sum\lambda_i=1}
     \sum_i s_i a_i/\lambda_i.
\]
在标准 Wick 基下 \(\delta_{\gamma,H}\) 向 W 创造腿 i 的系数为 \(\sqrt{n_iq_i}\)。固定 i 不同 W 所需的输入词互异。对每个 W 单独作加权 Cauchy 即知，任意原像都要付
\[
 \inf_{\lambda} f(\lambda),\qquad
 f(\lambda)=\sum_W\frac{w_W}{d_W(\lambda)},\qquad
 d_W(\lambda)=\sum_i n_iq_i\lambda_i/s_i .
\]
仅含可见腿的词略去。若原单项系数为 v，则 \(w_W=|v|^2\prod_j m_j!/\prod_{j\in W}q_j\)，\(m_j\) 是整词占数。固定任意正有理向量 u 和为一，取 \(g_i=\sum_W w_W n_i q_i/[s_i d_W(u)^2]\)。Cauchy 直接给
\(f(u)^2\le f(\lambda)\sum_i\lambda_i g_i\)，故下端是 \(f(u)^2/\max_i g_i\)。[cheap.py](cheap.py) 在 \(10^{-22}\) 格上逐项下舍 \(f(u)\)、上舍 \(g_i\)，精确复核 [u 的整数比例](weights.json)。选择 u 时的浮点算法与证明无关。

|历史单项|正向方法下端|反向方法下端|平均方法下端|现有真实平均上端|
|---|---:|---:|---:|---:|
|A|.02203883|.02986501|.02595192|.02292522|
|B|.02172136|.02894772|.02533454|.02244703|

若对 (1)、(2) 的有限时域随机积分也分别按等距或上述四矩方式付费，则 \(t\ge.008\) 时多付一因子。因为
\((1-e^{-2q_i t})/(4q_i)\ge 1/(250+4q_i)\)，每项范数门槛可乘
\[
 1+\min_i\sqrt{\gamma\|\partial_{-i}D\|^2/[(250+4q_i)s_i]}>1.43397 .
\]
故单看 A 正向，在前后半段合计的这种成本也至少 .03367855。此附加门槛不套用到已合并随机积分或其他路径控制。

结论限于上述逐项分离。保留 \(K^\top R\) 内积、先做投影再相消、求真条件散度原像、或直接按创新协方差的两个条件二矩矩阵共同估价，均不受此下端限制。继续使用[已验证创新公式](../density_hist_cov/PROOF.md)。不改变物理模型或相机，无新增抽样，未验证初态、步长或临界标度。

从仓库根核验，默认只读固定回执。

~~~powershell
python -B -X utf8 goal03_dynamic/density_hist_shift/cheap.py
python -B -X utf8 goal03_dynamic/density_hist_shift/direct.py
~~~
