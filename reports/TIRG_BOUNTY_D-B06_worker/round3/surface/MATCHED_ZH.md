# D-B06　若原 $\xi/L$ 保持正下界，系统必然失去一致的快速混合

这个结论针对**任意有界质量序列**，包括负质量，沿用原零场、固定驱动、真实三维 M1。它给出临界搜索应当区分的两类极限，不假定哪条调谐能够实现匹配。

## 1　命题

以 FIXED_MASS_ZH.md 开头的场 $\psi$ 和 $s=9t_{\rm phys}$ 计，$\tau_R$ 任意有界。记 $\mu_R$ 为当前单臂真实稳态，$P_s$ 为其 Markov 半群。定义
$$
 \chi_j=V\,{\rm Var}_{\mu_R}(\widehat\psi_j),
 \qquad \mathcal T_R=\inf\{s:\|P_s\|_{L^2_0(\mu_R)\to L^2_0(\mu_R)}\le1/2\}.
$$
$L^2_0$ 为零均值空间。此时间是最佳全状态平方可积预测的衰减时间，允许过去和未来用不同函数。若集合空则取无穷。它不等于预注册的首壳自相关时间，非可逆半群下也不自动等于谱实部隙的倒数。

若沿某列盒子 $\xi_{\rm 2nd}/L\ge b>0$，则对充分大 $R$ 有
$$
 \boxed{\quad\mathcal T_R\ \ge\ c_b\log\log R-C_b .\quad} \tag{1}
$$
同时，真实稳态的 Poincaré 常数（以扩散的 Dirichlet 形式 $E|\nabla f|^2/V$ 为单位）至少为 $\mathcal T_R/\log2$。这只证一个必要的慢化条件，没有给 $z$，也没有由此断言任意有限质量窗能达到 $\xi/L\ge b$。

## 2　从有限混合时间到稳态函数不等式

压缩到 $|n|\le 2R$ 的任何相关子空间，FIXED_MASS_ZH 式 (3) 和 Young 给漂移切线 $J$ 及伴随
$$
 \Re\langle v,Jv\rangle\le C\|v\|^2-c_0\|\psi v\|^2,\qquad C\ge1,\quad c_0>0 . \tag{2}
$$
这对 $D$ 换为 $D_h$ 也成立，因相位部分实部为零。$C$ 只依赖固定系数和质量窗。取 $T\ge1$ 使半群范至多 $1/2$，可取 $T\le 2+\mathcal T_R$。对任意光滑 $F$，
$$
 \tfrac34{\rm Var}_\mu F
 \le {\rm Var}_\mu F-{\rm Var}_\mu P_TF
 =\tfrac2V\int_0^T E\|\nabla P_sF\|^2ds
 \le C_1 e^{C_1 T}E\|\nabla F\|^2/V .
 \tag{3}
$$
末步用同步切线的范界 $e^{Cs}$ 和稳态 Jensen。反方向若 Poincaré 常数为 $C_P$，能量耗散给 $\|P_s\|\le e^{-s/C_P}$，故 $C_P\ge\mathcal T_R/\log 2$。

## 3　两条未来轨道上的有限时比较

取 $H\ge T$，在同一 $\psi(0)\sim\mu$ 上独立演化两条原未来至 $s\le H$。固定初态，分别对两条轨道取末端函数 $\widehat\psi_j$ 的初值梯度，内积的全平均即 $E\|\nabla P_s \widehat\psi_j\|^2$。复坐标取实、虚分量的贡献之和。相位共轭后仍是 FIXED_MASS_ZH 第 3 节的 $P_j,D_{j/R}$，这里只在 $[0,s]$ 传播伴随，系数按真实未来的反向顺序读取。定义
$$
 L_j(H)=2\int_0^H E\|\nabla P_s\widehat\psi_j\|^2 ds .
$$
下证体积一致比较
$$
 |L_e(H)-L_0(H)|\le C R^{-1}\exp(\exp(C H)).
 \tag{4}
$$

**有限时矩估计。** 在底层变量（一个稳态初值，两套独立未来白噪声）上，取导数
$\mathscr D=(V^{-1/2}\nabla_{\psi(0)},D_{W^1},D_{W^2})$。由 (3) 与方差分解的张量积，乘积律的 Poincaré 常数相对此导数至多 $C e^{CT}$。对每个用到的 $p=2,4,8,\ldots$，有
$$
 [F-EF]_p\le C_p e^{C_p T}[\|\mathscr D F\|]_p.
$$
对中心变量的 $p/2$ 次绝对幂用方差不等式，右侧梯度项用 Hölder 和 Young，再从二阶归纳即可。故 FIXED_MASS_ZH 式 (6) 的第二个常数改为 $C_p e^{C_p T}$。频率乘子、乘积规则保持，其中借助中心矩的乘子界多付 $C_p e^{C_p T}$，已计入下文的双指数。原场的 $\|\mathscr D\psi(t)\|_{\rm op}\le C e^{CH}/\sqrt V$ 由 (2) 给出，且 $E\|\psi\|^2\le C$ 由径向能量得到。故 $\mathcal A_p(\psi(t))\le C_p e^{C_p H}$。

对正反线性传播，取任意长度 $\ell\le1$ 的小段。与 FIXED_MASS_ZH 第 4.2 节的时空算子估计一样，(2) 给
$$
 \left\|\int_{t_0}^{t_0+\ell}\mathcal U(t_0+\ell,l)P M_{\psi_l} z_l\,dl\right\|_2
 \le C \left(\int_{t_0}^{t_0+\ell}\|z_l\|_2^2dl\right)^{1/2}.
$$
对偶证明中把指数换成衰减权 $e^{-2C(t_0+\ell-l)}$ 后再去掉，因段长不超过 1。对在该段传播的 $v$，取导后，初值贡献至多 $C_p e^{C_p H}\mathcal A_p(v(t_0))$。三次力项由上式及 $\mathscr D\psi$ 的算子界，付 $C_p e^{C_p H}\sqrt\ell\,\sup\mathcal A_p(v)$。主动项付 $C_p e^{C_p H}\ell\,\sup\mathcal A_p(v)$。因此取 $\ell=c_p e^{-C'_p H}$ 可吸收两项。

分段至多 $1+H/\ell$ 次。每段代价至多 $C_p e^{C_p H}$，故整段的 $\mathcal A_p$ 放大至多 $\exp(\exp(C_p' H))$。这一步不能假设 $P_s$ 是正规算子，亦没有将该常数视作与观察窗无关。

**方差和移位。** 对下文只含有限次乘法、投影、正反传播和有限时积分的任一协变场 $F$，
$$
 [\widehat F_n-E\widehat F_n]_2
 \le V^{-1/2}\exp(\exp(C_F H)).
$$
具体地，反向传递确定测试波 $e_n$。乘积、投影分别变为乘另一因子的共轭和取投影伴随。经过一次传播，先沿伴随返回初值，再对中间系数的每次一阶变分作用 $(\mathscr D\psi)^*$。乘法测试的二范用三个六范或两个四范，恰同 FIXED_MASS_ZH 第 4.3 节。到原场叶子得到 $C e^{CH}/\sqrt V$。反向生成的随机测试只算其 $\mathcal A_p$ 范，不作新的变分。由上面已证的有限时间界和有限乘积 Hölder，各有限积分至多再付 $H$，固定次数双指数乘积并入上式。最后用乘积 Poincaré。使用 (3) 时初值空间是**一份**真实稳态，未假定两个未来有独立初值。

具体比较如下。在固定 $P_0$ 上，按 $h$ 对传播求导，$D_h$ 的导数是常数乘子，故一次插入的期望至多 $\exp(\exp(CH))$，从 $h=0$ 到 $e/R$ 只须再付 $1/R$。在固定 $h=e/R$ 时，令 $P=P_0,Q=P_e,\Delta P=Q-P$。用 $J_h(l)$ 表示读到的未压缩切线，$A(l)=J_h(l)+I$，$v_B$ 满足 $\dot v_B=-v_B+B A^*v_B,\ v_B(0)=1$。写
$$
 F_P(s)=\int_0^s e^{-(s-l)} A(l)^* v_P(l)\,dl.
$$
则对另一路的末端测试 $w_s$ 有
$$
 \langle v_Q(s)-v_P(s),w_s\rangle
 =\langle\Delta P F_P(s),w_s\rangle+
 \int_0^s\langle\Delta P F_P(l),
 A(l)\mathcal U_Q(s,l)^* Q w_s\rangle\,dl.
$$
这里 $\mathcal U_Q$ 对应 $v_Q$。这是从差解减去 $\Delta P F_P$ 后直接作常数变易的结果。两条路分别替换一次。所有参与差配对的场从常数出发、平移协变，故在差掩码上均值为零。因两球对称差在 $O(R^2)$ 个非零频率上，逐频 Cauchy 用上式的方差界，得到 $O(R^2/V)$ 乘一个双指数。对 $s$ 积分仍有 (4)。

## 4　慢化下界

先给一个不依赖混合常数的 $\chi_0\ge c>0$。$J(\psi)^*1=-\tau-\Pi\psi^2/6-2aD^2\psi$，其二范平方的稳态期望一致有界。后者由径向 Itô 公式给出 $E\int\psi^4\le C$，因为 $|\int\psi |D\psi|^2|=|\int\psi^2 D^2\psi|/2\le\|\psi\|_4^2\|\psi\|_2/2$ 可被四次项吸收，噪声迹除以 $V$ 一致有界。用 (2) 对从常数 1 出发的伴随解作常数变易，得 $[\,\|v_0(s)-1\|\,]_2\le Cs e^{Cs}$。所以小的固定 $s$ 内 $\|E\nabla P_s\widehat\psi_0\|\ge1/2$，积分即得所需下界。

对 $H=KT$，$K$ 为正整数，方差耗散恒等式与半群性给
$$
 \chi_j=L_j(H)+V\,{\rm Var}_\mu(P_H\widehat\psi_j),
 \qquad 0\le\chi_j-L_j(H)\le4^{-K}\chi_j .
$$
若 $\xi_{\rm 2nd}/L\ge b$，有 $\chi_0-\chi_e\ge d_b\chi_0$，$d_b=(2\pi b)^2/(1+(2\pi b)^2)$。取 $4^{-K}\le d_b/2$。式 (4) 给
$$
 c\, d_b/2\le L_0(H)-L_e(H)\le C R^{-1}\exp(\exp(CKT)).
$$
取两次对数，再用 $T\le2+\mathcal T_R$ 得 (1)。若 $\mathcal T_R=\infty$，结论直接成立。

另由 (2) 对任一线性模态直接给
$$
 V\,{\rm Var}(P_s\widehat\psi_j)\ge \chi_j-Ce^{Cs}.
$$
若能独立证明 $\chi_j$ 发散，相应模态的可预测方差至少要到对数时间才能丢掉固定比例。此处可预测性允许用初始全场。原首壳两时自相关可能更早衰减，不能反过来用上述下界代替它。

**逻辑范围。** 充分大固定正质量区直接构成 $\xi\to\infty$ 且全状态快速混合的例子。这里的结论排除 $\xi/L$ 保持正下界且全状态仍一致快速混合。两者之间还有 $\xi/L\to0$ 但确有慢化的可能。没有把这三个命题等同。
