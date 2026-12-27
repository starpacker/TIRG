# 接受真实隐藏受力谱底，转向可预测不可逆流的时间逆谱：独立复核与精确 stationary Lyons–Zheng 桥

## 1. 协作方新证据直接核对与纠正理论路线

已从用户共享的实际 TIRG_Phase03_replay.zip 取得完整证明及复算包，而非引用对话摘要。ZIP SHA256 e57f2101631bcf5ccd4e2877ae7eb3977e5207c57a7475806914b1cd092f1cc3；79 项 SHA256 全部通过，用原 replay.py 在独立工作区复算 **10/10** 入口，输出与归档逐字节相同。证明文件 hidden.md SHA08a2f5bbe6fd53fa78de97111c7ecbc9f79869a8603beec6d5e5f4d2289b4879；joint.md SHA75b3293f97bc4bdda29db1070f82451de8ac0af730c295f5e792fdadc7c4160c。这里验证程序与输入回执，不冒称从零重新认证上游全部 density/coverage 条件。

实际 hidden.md 的关键构造已直接阅读：固定物理内部环带内选局域归一化波包，取各胞元初点决定的适应符号移位；环外完整双边历史逐路径不变，低模 drift / φ² / ∇φ² 联合多项式变化不为零，路径 Fisher 代价有限。多向量时间测试给条件残差谱矩阵下端
\[
d\boldsymbol\nu_{\rm res}(\omega)\succeq c_\Omega D\,I_3\,d\omega/(2\pi),
\]
固定 UV、u 有正下界且有限上界、r,g,H 物理一致有界、固定内部空间环带及非零整数低模。其结果特别推出 \(\liminf_{\kappa\to\infty}E|b_L|²/D>0\)。读过证明的核心变分、方向多项式下端、环带移位及 H¹ 时间测试步骤；正式出版仍应独立逐行审查边界与正则化条件。它说明 9920f2b 的有限 R3–5 静态下降**不能无限外推**。故之前以 βκ=O(κ^-2) 为条件的 80bed3/eae586e 上界，在这些固定物理 UV 渐近条件下不能直接闭合 θ。条件恒等式本身保留，必须换估计量，而不是重做同类静态轨迹。

实际 joint.md 给任意 bounded 左右联合电影测试的完整中频残差界（不再是上次 separable witnesses）。若真实 Q 是 stationary Markov residual，形式 commutator 的 L1 项以真实白化无噪信号的时间偶模数 Mλ 及 arm MI 价格：
\[
(\lambda\Delta)^{-1}\int_0^\Delta \|\mathcal T_s\|_{L^1(dy\,dz)}ds
\le (|\zeta|/\lambda)(\sqrt{n_L}+\sqrt{n_R})M_\lambda
+4\sqrt{C_LC_R}/\sqrt{\lambda\Delta}.
\]
两侧同号时另有其原证明规定的熵差项。完整条件和 actual normalizations 见该 proof，不把其替代 12×12 instantaneous criterion。下一节给出无需原始 βκ 衰减的真实 Mλ 新充分条件。

协作方原零外场固定盒连续稳态条件区间为 A [0.00287695616,48.119095] μnat，B [51.09157562,134.10304584] μnat，严格分离至少 2.97248062 μnat。B 整片随机翻转全场 sign 后独有方向 KL 贡献条件下界 0.97195 μnat，A 和任意两模分布不变。沿用原上游条件，非新抽样。原离散 MH 启动区间宽度 21.646514，Gate D 仍未通过。绝不混用与新共轭场 R3–R5。

## 2. 真实 stationary Lyons–Zheng 消去总漂移，包括隐藏可逆受力底

真实物理 stationary SDE，D=κ^-3，\(L_\pm=-\mathscr H\pm A\)，A=v·∇。取真实白化低 Fourier coordinates h_i，Dirichlet \(\mathcal E(h_i)=D E|\nabla h_i|²\)（真实固定增益下 Oκ^-2）。在任意 t，正向/真实时间反向的 Itô 对同一路径给
\[
h_i(X_t)-h_i(X_0)
=\int_0^t L_+h_i(X_s)ds+M^+_{i,t},
\]
\[
h_i(X_0)-h_i(X_t)
=\int_0^t L_-h_i(X_s)ds+M^-_{i,t}.
\]
这里 M^- 在反向 filtration 下为 martingale，第二式按反向时间取增量。相减：
\[
\boxed{h_i(X_t)-h_i(X_0)=\int_0^t A h_i(X_s)ds+
\tfrac12(M^+_{i,t}-M^-_{i,t}).}
\]
不使用总漂移 B 或 stationary score Hessian。**全部 symmetric drift 精确抵消**，包括 hidden.md 刚证明的可逆受力涨落底。对紧支撑确定性时间测试 w，用相同正反权重（反向按时刻翻转）得到 \(\int w dh=\int w Ah dt+ (M^+(w)-M^-(w))/2\)。两 martingale 可高度相关，不假定独立；各自 variance \(2\mathcal E(h_i)\int w²\)，故差的一半的二范≤\(\sqrt{2\mathcal E(h_i)}\|w\|_2\)。

选真实 shift-invariant 信息域 \(\mathcal G\) 含全部 noiseless low coordinate history（可含其他实际外场信息）。这只是数学 conditional information，不向相机添加实际曝光。因 \(\int w dh_i\) 对 \(\mathcal G\) 可测，条件投影：
\[
\int w dh_i=\int w\,\bar a_i(t)dt+
\tfrac12 E[M^+(w)-M^-(w)\mid\mathcal G],\quad
\bar a_i(t)=E[A h_i(X_t)|\mathcal G].
\]
选尽可能小的此类 \(\mathcal G\)，可取真实低坐标双边连续史本身。注意不能把它错误替换成只有有限带噪声电影的 sigma-field；若不含端点真信号，左边需再投影而非原增量。projection contraction 保留 Brownian 上端。条件预测时间平稳，且时间 shift 与投影可交换，故有谱测度 \(\nu_{\bar a_i}\preceq \nu_{A h_i}\) 的正半定意义。对任意 η>0，以频谱测度表示：
\[
\boxed{d\nu_{\dot h_i}\preceq (1+\eta)d\nu_{\bar a_i}
+2(1+\eta^{-1})\mathcal E(h_i)\,d\omega/(2\pi).}
\]
这个上界与协作方隐藏受力 floor 相容。可逆时 A=0，\bar a_i=0，受力残差仍可能严格正。

## 3. 与实际联合中频 bound 的直接接口

取 \(w_\lambda(t)=e^{-\lambda t}\mathbf1_{t\ge0}\)，先用有限时间光滑截断再在 L² 与稳定谱范下取极限。stationary \(h_i\) 有有限二矩：
\[
\|\int_0^\infty e^{-\lambda t}dh_i\|_2²=
\int \frac{\omega²}{\lambda²+\omega²}d\nu_{h_i}.
\]
定义真正可预测 current inverse spectrum
\[
\mathcal U_\lambda^\mathcal G=\sum_i\int_\mathbb R\frac{d\nu_{\bar a_i}(\omega)}{\lambda²+\omega²},\quad
\mathcal E_h=\sum_i\mathcal E(h_i).
\]
\(\|w_\lambda\|²=1/(2\lambda)\)。直接取向量 L² norm 与 Minkowski 而不先平方，得到 sharp useful form
\[
\boxed{ M_\lambda
\le \sqrt{2\mathcal U_\lambda^\mathcal G}+\sqrt{2\mathcal E_h/\lambda}.}
\]
Mλ 是协作方 joint.md 的相同真实时间偶白化 signal 模数，不从四个等时 lag 推断连续。对任何实际 \(\lambda_0=\kappa^{-\alpha}\), α<2，若 \(\mathcal U_{\lambda_0}^\mathcal G=O(\kappa^{-2\varepsilon})\)，就得到真实 joint 上端至少 \(\min(\varepsilon,1-\alpha/2,z/2-\alpha/2)\) 的中频负幂（Δ∼κ^z、固定帧数有界容量）。不需要原始 βκ 衰减，真正条件是 **相机潜在低坐标历史能预测的不可逆流逆谱**。这比 unconditioned full \(A h_i\) potential norm 更针对隐藏环带。仍欠 actual \(\mathcal U\) 的增长上界与临界 λΔ=O(1) 的额外 signed cancellation；Brownian 正常弛豫 floor 在临界带不会自己消失。

可核查关系：若不用 conditional projection，
\[
\int(\lambda²+\omega²)^{-1}d\nu_{F}(\omega)
=\lambda^{-1}\Re\langle F,(\lambda-L_+)^{-1} F\rangle
\le \lambda^{-1}\langle F,(\lambda+\mathscr H)^{-1}F\rangle.
\]
最后由 skew-adjoint resolvent energy。协作方 joint.md Eq.4 的 unconditioned 可逆 inverse-Fisher sufficient condition 因此仍有效（此处 Minkowski 形式常数较松，但保留真实 conditionable current）。注意一边是物理时间谱，一边是真 \mathscr H 谱；不混为同一个谱。

## 4. 真正可用的 variational corrector

令 \(G=\lambda+\mathscr H\), real h，真实 \(u=(G-A)^{-1}h\)。公共闭型上对任意 p：
\[
\Re\langle h,u\rangle-
[2\langle h,p\rangle-\|G^{1/2}p\|²-\|G^{-1/2}Ap\|²]
=\|G^{1/2}(u-p)-G^{-1/2}Ap\|² .
\]
sup 由 (G+A)p=Gu 的 admissible form solution 给出（或用截断逼近）。因此实际 time-even 模数有确切 variational 表达（\(q=\lambda p\)）：
\[
\boxed{\tfrac12 M_\lambda(h)^2=
\inf_q[\|h-q\|²+\lambda^{-1}\mathcal E(q)+\lambda^{-1}\|G^{-1/2}Aq\|²].}
\]
这使之前真实 quadratic field redefinition 的 q=h+g φ² 的白化低分量成为**合法 trial，不替换物理相机**。其 discrepancy 与 transformed Dirichlet 可用同静态样本估计，且 E(q)=Oκ^-2 由 J²低块矩与固定 cutoff；真正需要攻克的是 A q 的 signed inverse spectrum，不能因为加性 drift curl 消去就设它为零。

## 5. 负对照和复算

35 个 analytic reversible Gaussian slow+fast mixture：真实 raw B/D≥1/2 的 floor 仍与 Mλ 中频趋零、真实 v=0 完全一致。64 个 analytic stationary rotating OU 测试均满足 predictable-current / Lyons–Zheng 上界；零物理轨迹。详见审计 JSON。
 
结论：实际 static β 衰减不是全尺度可用条件；真正应约束的现已明确为 **可预测不可逆流的低频逆谱**（外加 actual critical odd correction）。下阶段不重复总 drift 二阶静态采集。R6 与确认集封存，Gate D 未通过。
