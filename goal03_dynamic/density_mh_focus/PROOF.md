# 离散启动的接受门和 B 三腿涨落

原三维 Gibbs 启动的 MH 电影中，隐藏模可以影响每次接受与拒绝，但不能按未来四次可见创新的联合结果选择本次接受。这一限制把原 B 三腿方向 KL 条件下端提高到 \(3.012551200146\,10^{-5}\) nat，换回两臂对数宽度得到 \(W_R\le22.156723185025\)。[旧宽度](../../goal03r4_next/FIFTH.md)的改善量仅为 \(0.02856425\)。这不分离启动记忆和稳态流，不能决定重开或三维标度。

[复算表](checked.json) 用十进制字符串向外取整。仅替换 [B 的被动二矩](../../goal03r4_next/b_noise/PROOF.md)第 5 节的单边条件矩阵，不换见证、不增加观察者可用通道。

## 1　保持被动门的条件创新

\(h=.001,\ q=(10,19,46)\)。被动提议为 \(z=x-h\nabla H(x)+\sqrt{2h}\xi\)，\(\xi\) 为 123 实维白噪声，
\[
 H(x)=\tfrac12\langle x,Qx\rangle+\int x^4/24,\quad Q_k=1+9|k|^2,\qquad \pi(dx)\propto e^{-H(x)}dx .
\]
给定被动提议密度 \(p_x(z)\)，用 \(\min(1,\pi(z)p_z(x)/[\pi(x)p_x(z)])\) 接受，否则停留在 x。接受支的双点密度等于两个有序密度之较小者，拒绝支在对角线上。故被动核 P 在 \(\pi\) 上自伴。以下所有条件矩均限这一被动链，真实驱动和原 48 步前缀在第 4 节付回。

对任意已知实数 \(x\) 和标准实高斯 Z，本次二值接受 \(I\) 可依赖所有当前创新、过去和独立门。若 Z 是当前创新沿任一预先确定的单位方向的投影，则对任意 \(\sigma>0,\ s=|x|/\sigma\) 有
\[
 E[(x+I\sigma Z)^2\mid\mathrm{past}]
 \le x^2+\sigma^2[1+g(s^2)],\qquad
 g(s^2)=2s\phi(0)-\Phi(2s)+1/2 .
\]
直接逐点取两个平方的较大者，在 \([-2s,0]\) 积分负增量即得。对 \(\sigma=0\) 用连续延拓。设 \(z>1\)，
\[
 p_z=\phi(0)(1-e^{-2z^2})/z,\qquad
 c_z=\max\left(1,\tfrac12+\phi(0)\{z(1+e^{-2z^2})+e^{-2z^2}/(2z)\}\right).
\]
则右侧至多 \((1+p_z)x^2+c_z\sigma^2\)。确实 \(g'(s^2)=\phi(0)(1-e^{-2s^2})/s\)，其随 s 先增后减，因 \(e^{2s^2}-1-4s^2\) 的唯一正根小于 1。故 \(1+g(y)-p_zy\) 最大值只可能在 0 或 \(z^2\)，后者用 Mills 估计 \(1-\Phi(2z)\le\phi(2z)/(2z)\)。这个推导没有假定条件于接受后仍为高斯，也没有假定给定标量投影时门独立。

## 2　四次尝试上的有向线性和

沿用[前期的正则排序](../../goal03r3/orthogonal/capacity/PROOF.md)，记 \(U_i\) 为起场原复模，\(X_i=\sqrt{q_i}U_i\)，\(H_0=\sum_{|k|\le3}(Q_k+1/2)^{-1}\)，\(\alpha_i=1-h(q_i+H_0/2)\)。按尝试时刻 \(n=0,1,2,3\) 编号，接受集合为 \(A=\{n_0<\cdots<n_{m-1}\}\)。实际末场为
\[
 \alpha_i^m U_i+\eta_i+R_i,\qquad
 \eta_i=\sqrt{2h}\sum_{j<m}\alpha_i^{m-1-j}\xi_{n_j,i},
\]
其中 \(R_i\) 为逐次真实中心化三次力的和。提议实白噪声的复模满足 \(E|\xi_{n,i}|^2=1\)。冻结 \(c_i\) 按整体反号后取正，见 [reverse.py](../../goal03r3/weakdual/spectrum/reverse.py)。对每个三角，展开有向边的实部，除去纯起场和所有含 R 的项，得
\[
 Y=\operatorname{Re}\sum_{i=0}^2[D_i(m)U_j U_k\eta_i-c_i U_i\eta_j\eta_k],
 \qquad D_i(m)=c_i-c_j\alpha_k^m-c_k\alpha_j^m ,
\]
\(j,k\) 为另两条腿。下文对十二个读数除 \(\sqrt{12}\) 并列为实向量。每个方向的创新由同一提议产生，各个三角之间允许共享模和共轭。

从 Y 抽出同样归一化的
\[
 T=\sqrt{2h}\operatorname{Re}\sum_{n,i} I_n b_{ni}U_j U_k\xi_{n,i},\qquad
 b_{ni}=t_{ni} D_i(4)\alpha_i^{3-n}.
\]
[accept4.py](accept4.py) 的 factor/1000 给出固定 \(t_{ni}\)，仅影响不等式。条件于起场，任一实向量投影在每步门之前均为一维高斯，方差由 \(b_{ni}\) 和起场给出。令 \(\mathcal G(P,B;x)\) 表示[原条件高斯矩阵](../../goal03r4_next/b_noise/PROOF.md)的二阶矩阵。\(P_i,B_i\) 为单项式 \(X_jX_k\xi_i,\ X_i\xi_j\xi_k\) 的系数平方。不同 i 的一次创新互相正交，不同壳对的二次创新互相正交，两类间也正交，所以该矩阵关于六个参数可加、非负齐次。第一步用 \(I_0^2\le1\)，以后逐步用第 1 节，得到
\[
 E[TT^T\mid X]\preceq \mathcal G(M,0;X),\quad
 M_i^{(0)}=\frac{2h b_{0i}^2}{q_jq_k},\quad
 M_i^{(n)}=(1+p_{z_n})M_i^{(n-1)}+c_{z_n}\frac{2h b_{ni}^2}{q_jq_k}
\]
其中 \(z=(1.21,1.40,1.83)\)，\(M=M^{(3)}\)。这里用的是尝试序号 n，不是第几个被接受的创新。

## 3　只对差项放宽门

令 \(\mathcal H\) 为四个预场都满足[原拒绝界](../../goal03r4_next/b_lower/refusal.py) \(y=5.9,\ \gamma=295\) 的事件，对应单步拒绝上端 r 和预场例外质量 \(\epsilon\)。在任一接受字上，拒绝时状态不变，故可先把所有拒绝提议逐个积分，代以 r，再把接受因子放至 1，最后去掉事件指示。对 \(Y-T\) 这样做，令 \(\sigma_i(m)^2=2h\sum_{a<m}\alpha_i^{2a}\)，得到
\[
 E[1_{\mathcal H}(Y-T)(Y-T)^T\mid X]\preceq\mathcal G(E,F;X)
\]
\[
 E_i=\frac{2h}{q_jq_k}\sum_{A\ne\varnothing}r^{4-m}\sum_{l<m}
 [D_i(m)\alpha_i^{m-1-l}-b_{n_l i}]^2,\qquad
 F_i=\sum_{A\ne\varnothing}r^{4-m}\frac{c_i^2\sigma_j(m)^2\sigma_k(m)^2}{q_i}.
\]
空字为零。对各方向作 Young，\(\lambda=.348\)，条件主项的六参数上包为
\[
 (1+\lambda)(M,0)+(1+1/\lambda)(E,F).
\]
第一项利用 \(E[1_{\mathcal H}TT^T\mid X]\preceq E[TT^T\mid X]\)，没有把未来良好事件放进单步条件分布。由 PSD 顺序及 [orbit.components](../../goal03r4_next/b_noise/orbit.py) 的固定方向重叠矩阵公式得主项 HS 二范 \(<13.838567\,10^{-6}\)。例外字支付 \((4\epsilon\sum_{m=1}^4\binom4m M_{8,m})^{1/4}<.229875\,10^{-6}\)，其中 \(M_{8,m}\) 为完整高斯主项八矩上包，见[原条件矩阵推导](../../goal03r3/orthogonal/CONTRACTIONS.md)。完整条件矩阵 HS 二范先开平方再加 [tails.addenda](../../goal03r4_next/b_noise/tails.py) 的纯起场和三次力余项四范 \(<.000981614\)，得到完整单边 \(g<22.395660\,10^{-6}\)。

## 4　原五帧的同一事件

由 [被动逆向切半恒等式](../../goal03r3/orthogonal/CONTRACTIONS.md) 和[已核单边四范平方](../../goal03r4_next/b_noise/edge.txt) \(f\le3.818418\,10^{-5}\)，四边平均读数的轨道平方在被动律下有二范
\[
 \ell\le (1+\sqrt2)\sqrt{f^2+g^2}/8 <13.358851\,10^{-6}.
\]
只在积分中先平方后平均，原观察者仍只见一组三腿。按 [b_mass](../../goal03r4_next/b_time/b_mass.txt)，被动均值上端 \(m=3.671213586\,10^{-6}\)，\(H(.9)\) 偶似然半径 \(v=.109208279\)，读出上端 \(3.222704\,10^{-7}\)。中心化后，真实截幅 .48 的二矩满足
\[
 M_B\le m+v\sqrt{\ell^2-m^2}+3.222704\,10^{-7}+.48^2(4.72\,10^{-12})<5.3962104138965\,10^{-6}.
\]
这里 \((1+v^2)m^2<\ell^2\) 对代入的两个上包成立，故最大化较小的真实均值时可用 m。最后一项为回到原电影的换核费。真实均值仍用[相邻反向积分](../../goal03r4_next/b_time/PROOF.md) \(\mu_B\ge9.0156193733\,10^{-6}\)，\(q_*=\mu_B^2/M_B\)，按原式 \(I_B\ge2\sum_{j=1}^5 q_*^j/(2j-1)\)。[第五组](../../goal03r4_next/fifth_bounds.json)中其余三端不动。

沿用条件失败上限 .01178939827514 和上游理想独立辅助输入、逐行数值保护及选择条件。本计算不再抽样，截断和例外门已计费，制备仍从被动 Gibbs 经过完整前缀。固定原步距只估计离散对象，未界其相对于连续时间的偏差。即便在原记账中去掉 \(v\sqrt{\ell^2-m^2}\) 全部费用，保留其余各项和三端也只能得到约 21.55 的宽度。这个诊断仅限制本支的单项改进幅度。

在仓库根分别运行

    python -B -X utf8 goal03_dynamic/density_mh_focus/accept4.py
    python -B -X utf8 goal03_dynamic/density_mh_focus/audit.py

第一条以 mpmath.iv 向外舍入并只读对比。第二条独立恢复原系数、展开全部接受集合的多项式，以高精度复核主递推、余项和宽度。该数值核验不替代第 1 节的全域不等式。
