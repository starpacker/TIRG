# 让同一个隐藏噪声方向在真实稳态中持续工作

[原秩一置换](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/stationary/POSTERIOR_ZH.md)按指定终点和剩余时长选择方向。今天改用**不读时钟、不设终点**的状态函数。由此得到三个结果。

1. 对任意目标物理频率，都有只依赖当前微观态的至多两个隐噪方向，使给定可见热历史后剩余的真实谱功率在该频率上等于全部功率。零频只需一个方向，任意频率用一个方向可保留至少一半。每个频率可以有不同的选择。
2. 同一个严格平稳的条件分布满足**所有**场观测的联合有号等式，包括全部 Fourier 方向和真实非线性漂移。没有随时间变化的能量端点项。
3. 静态易感度若发散，则要么单个平稳隐噪方向也能使条件易感度发散，要么完整微观态的预测记忆和被测模自身的相关时间必须强烈分离。第 4 节给出只用原两种相关函数的定量条件，不要求单指数衰减，允许反号和振荡。

## 1. 双边真稳态上的可见记录

沿用[原 M1](ERASE_ZH.md)，$D=1/V$。独立增加一份同维 Brownian 运动 $B$。取任意 Borel 正交投影 $U(x)$，秩为 $r$，只改变可见记录
$$
 dW'_t=(I-U(X_t))\,dW_t+U(X_t)\,dB_t,\qquad
 \mathcal G_t=\sigma(W'_v-W'_u:u<v\le t).
$$
真过程 $X$ 始终由原 $W$ 驱动。$W'$ 的增量对共同过去为标准 Brownian 增量，因连续鞅括号为单位矩阵。这里不提供 $X_t$、$U(X_t)$ 或任何额外初态给观察者。隐藏投影可从真态计算，不等于实验相机可执行的操作。$\mathcal G$ 是从负无穷起的可见噪声记录，条件分布按平移等变版本取，以下使用的所有联合平均严格平稳。

对实光滑多项式观测 $g$，设 $\hat g_t=E[g(X_t)\mid\mathcal G_t]$，$g^\perp_t=g(X_t)-\hat g_t$，$a_g=\widehat{(I-U)\partial g}$，$\partial$ 表示列梯度。则
$$
 d\hat g_t=\widehat{\mathcal Lg}_t\,dt+\sqrt{2D}\,a_g(t)^\top dW'_t . \tag{1}
$$
在任一有限时间段，未来可见增量独立于共同过去，故漂移投影只需投到当前。对可见增量的所有预测积分作配对，真实交叉括号是 $I-U$。有限段的 Brownian 鞅表示允许已有的 $\mathcal G$ 初始信息，遂得 (1)。固定盒内可用图范数与梯度二范数极限推广，亦可分别处理复观测的实虚部。

用两份稳态乘积公式相减，得到对任意 $g,h$ 的等式
$$
 -\tfrac12 E[g^\perp\mathcal L h+h^\perp\mathcal L g]
  =D E[\partial g\cdot\partial h-a_g\cdot a_h].                     \tag{2}
$$
右边的二次型恰为
$$
 D E\{\|U\partial g\|^2+
     \|(I-U)\partial g-\widehat{(I-U)\partial g}\|^2\}\ge0 .
$$
特别地 $d=X-\hat X$，$R=\hat U$，对任意确定实对称矩阵 $M$，
$$
 \boxed{\quad -E\langle Md,b(X)\rangle
          = D E\operatorname{tr} M(2R-R^2).\quad}                   \tag{3}
$$
$0\preceq R\preceq I$，$r\le\operatorname{tr}(2R-R^2)\le2r$。这对每个投影和全部交叉配对同时成立，无需先找能量放大区间。若 $V E\|d\|^2\to\infty$ 且 $r$ 固定，则把 (3) 除以 $E\|d\|^2$ 后，右端对所有 $\|M\|_{\rm op}\le1$ 一致趋零。左端包含**同一个后验**中的线性项、主动力与三次反馈。其符号虽已固定，仍需严格正的比例下界才能排除大方差。

## 2. 真实频谱的精确选择

取中心化的单位实线性读出 $f$。先固定盒和实频率 $\omega$，令
$$
 p_\omega=\int_0^\infty e^{-i\omega t} P_t f\,dt,\qquad
 v_\omega=\partial p_\omega,\qquad (i\omega-\mathcal L)p_\omega=f .
$$
这里不需要体积一致的衰减。固定盒的椭圆扩散有负四次径向漂移，取 $1+\|X\|^2$ 作 Lyapunov 函数，在每个固定球由正连续转移密度得小集，固定盒几何遍历给 $\|P_t f\|_{L^2(\mu)}$ 的指数尾。或沿用[原固定盒时钟](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/CLOCK_GAP_ZH.md)的收敛。按单位时间段用 $2D\int_t^\infty E\|\partial P_s f\|^2ds=\|P_t f\|_2^2$ 与 Cauchy 可知梯度也在时间上一范可积。截断积分满足生成元等式带趋零的末项，故 (1) 同样适用。

定义 $S_g(\omega)=\lim_{L\to\infty}L^{-1}E|\int_0^L e^{-i\omega t}g_t\,dt|^2$。由原方程、(1) 分别对 $e^{-i\omega t}p_\omega(X_t)$ 和其投影积分，除以 $\sqrt L$ 后端点在二范数消失。鞅等距和交叉等距给
$$
 \begin{split}
 S_f(\omega)&=2D E\|v_\omega\|^2,\qquad
 S_{\hat f}(\omega)=2D E\|\widehat{(I-U)v_\omega}\|^2,\\
 S_{f^\perp}(\omega)&=S_f(\omega)-S_{\hat f}(\omega)
       \ \ge\ 2D E\|U v_\omega\|^2 .                              \tag{4}
 \end{split}
$$
实际上 $f^\perp_t$ 对**全部双边**可见增量正交，未来增量独立于当前全部信息，故在任意时段对所积分的整个信号这也是给定全部可见噪声后的均方最优误差。这里所有时间极限均先在固定盒取。

逐态将 $\Re v_\omega,\Im v_\omega$ 张成的实空间包含在 $U$ 中，即有
$$
 \boxed{\qquad S_{f^\perp}(\omega)=S_f(\omega).\qquad}              \tag{5}
$$
可用有序实基补足至固定秩，零频只需秩一。若只许秩一，取 $\Re v_\omega(\Re v_\omega)^\top+\Im v_\omega(\Im v_\omega)^\top$ 最大特征向量，保留至少一半。简并处用确定可测选择。对于质量随盒变化、$\omega_R\to0$ 的窄峰，(5) 在每盒的每个指定中心精确成立。没有把一个频点上的等号外推至整段频带或等时方差。

同一 $U$ 对整个频带 $J$ 的保证可用
$$
 B_J(x)=\int_J \Re(v_\omega v_\omega^*)\,\frac{d\omega}{2\pi}
$$
的前 $r$ 个特征方向。频带内的误差谱积分至少为 $2D E\sum_{j\le r}\lambda_j(B_J)$。这只是下界，另有 (2) 所示的条件波动费用。$J=\mathbb R$ 时由 Parseval，$B_J$ 是下一节的实 Gram 矩阵。

## 3. 静态易感度和一条固定的状态规则

记 $\chi=V E f^2$，$g_t=\partial P_t f$，$I=\int_0^\infty E\|g_t\|^2dt=\chi/2$，
$$
 G_f(x)=\int_0^\infty g_t(x)g_t(x)^\top dt,\qquad
 \chi_{\rm hid}=\sup_{U=U(X),\ \mathrm{rank}\,U=1} V E|f^\perp|^2 .
$$
将 (2) 用于 $P_t f$ 并对 $t$ 积分，得
$$
 V E|f^\perp|^2=2\int_0^\infty
  \big(E\|g_t\|^2-E\|\widehat{(I-U)g_t}\|^2\big)dt
 \ge 2E\operatorname{tr}(UG_f).                                   \tag{6}
$$
因此 $\chi\ge\chi_{\rm hid}\ge2E\lambda_1(G_f)$。取 $G_f$ 的逐态第一特征方向即可实现后一保证，并非要求解最优非线性过滤器。再取时间 Gram 核
$$
 H(t,u)=I^{-1} E\langle g_t,g_u\rangle,\qquad t,u\ge0 .
$$
它在 $L^2(\mathbb R_+)$ 上正、迹为 1。逐态将 $g_t$ 看作从时间平方可积函数到实 Fourier 向量的积分算子核。算子与伴随的两种乘积有相同非零本征值，故
$$
 \frac{\chi_{\rm hid}}{\chi}\ge
 \frac{E\lambda_1(G_f)}I\ge\lambda_1(H)\ge\|H\|_{\rm HS}^2 .          \tag{7}
$$
最后一步用迹为 1。没有把不同延迟的逐态方向假定为同向。

## 4. 只用原场两种记忆的强制分离

定义真实相关和可预测方差
$$
 c(h)=\frac{E[f(X_0)f(X_h)]}{E f^2},\qquad
 p(h)=\frac{E|P_h f(X_0)|^2}{E f^2}.
$$
$p$ 用同一完整初态、独立未来热浴的两份原过程即可得到，随 $h$ 单调不增。对任意 $T>0$ 有
$$
 \boxed{\quad\frac{\chi_{\rm hid}}{\chi}
 \ \ge\ \frac2T\int_0^\infty
   (|c(h)|-\sqrt{p(T)p(T+h)})_+^2\,dh .\quad}                      \tag{8}
$$
证明只需对 $E[P_t f\,P_{t+h} f]$ 求导并用不变性，得到
$$
 \int_0^T H(t,t+h)dt
 = c(h)- E[P_T f\,P_{T+h} f]/E f^2 .
$$
沿对角平移方向作 Cauchy，再对 $h\ge0$ 积分乘 2，由核的对称性及 (7) 即得。式 (8) 中的 $U$ 可以始终选 (6) 的同一个 $G_f$ 最大特征方向，包括同时检验所有 $T$ 时。

例如令 $T_*=\inf\{t:p(t)\le1/4\}$，$\ell=|\{h\ge0:|c(h)|\ge1/2\}|$ 是物理时长，允许不连通。直接有
$$
                 \chi_{\rm hid}\ge\frac{\chi\ell}{8T_*}.             \tag{9}
$$
于是若 $\chi\to\infty$，且两类时长同阶，**同一平稳秩一后验就必须保留固定比例的静态方差**，且 (3) 精确成立。更一般地只要 $T_*/\ell=o(\chi)$，就必须保留发散的条件易感度。反过来，若所有平稳秩一规则都只有 $O(1)$ 的归一误差，那么完整初态预测方差降至四分之一必须比该模相关时长至少长出 $\Omega(\chi)$ 倍。可用任何 $0<b<a<1$ 和 $\{|c|\ge a\}$、$\{p\le b\}$，系数换成 $2(a-b)^2$。该条件只依赖真实时间相关，未代入涨落耗散关系或任何待测指数。

还有一个对原谐振峰的直接检验。固定一个目标频率，使用 (5) 的投影。若其等时条件易感度仍有界，而 $V S_f(\omega)$ 发散，则这个平稳条件误差的谱高与总方差之比至少按 $V S_f(\omega)$ 的量级增长。故它必须拥有很大的该频率归一积分响应。不能把这种窄而高的谱直接当成静态方差发散。

## 5. 结论边界

对静态问题，(8) 给出的是充分的转移条件以及条件失败时必须核对的时间分离。对真实有号问题，(2)–(3) 确定的是**总量**，若右端有界而 $V E\|d\|^2$ 发散，主动驱动与非线性仍可能和线性项在主阶抵消。对物理频率，(5) 表明可以完全在同一个平稳后验中研究指定谱峰。上述各式都没有预先认定峰存在，亦未将隐噪记录等同于原五帧相机。
