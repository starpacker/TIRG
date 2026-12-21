# 由后续密度半径重新定价梯度能量

对原三维连续主动稳态，采用相同密度、原生成元和同一个比较高斯，得到
\[
 \boxed{\mathcal E=\gamma|\nabla \rho|^2\le28.216558312796938},\qquad
 \rho=d\mu/d\gamma .
\]
这是可单独使用的梯度能量上端。它可以支付任意零常数源的 OU 负一范乘 \(\sqrt{\mathcal E}\)。若此前某个联合式中 E 与别的余量已在同一个不等式里共享，不能把这里的数值当作可另行扣取的能量。

## 1　直接配对

由[补偿场核验](../density_compensate_check/REVIEW.md)，用正 OU 算子 H、\(2V=\delta_\gamma D\) 和
\(b=43.278024329371240,\ \eta=.632310375\)，有
\[
 Q(f,g)=\gamma[f(b+\eta H-V)g],\qquad Q(f,f)\ge0 .
\]
对真实密度，\(\mathcal E=\gamma V\rho^2\) 由真实平稳方程及相同的尾部截断得到。设 \(\sigma=\|\rho-1\|_2\)，故
\[
 Q(\rho,\rho)=b(1+\sigma^2)-(1-\eta)\mathcal E .
\]
令 \(P=(b+\eta H-V)g+L\psi\)，\(a=\gamma P,\ d=Q(g,g),\ p^2=\gamma(P-a)^2\)。这里 \(g,\psi\) 是固定多项式。由 \(\mu L\psi=0\)，
\[
 Q(\rho,g)=a+\gamma[(\rho-1)(P-a)]\ge a-\sigma p .
\]
取[完整质量证书](../density_mark_center/PROOF.md)的[两个上端](../density_mark_center/mass_checked.json)
\(s=.4251917227372341,\ s_2=.1807880010842570\)，分别控制 \(\sigma,\sigma^2\)。
对每个试探均核验 \(d>0,\ a-sp>0\)，由 Q 上 Cauchy 得
\[
 \boxed{\mathcal E\le
 \frac{b(1+s_2)-(a-sp)^2/d}{1-\eta}} . \tag{1}
\]
取 p 的上端会使分子增大，故有效。
[energy.py](energy.py) 用[直接有理图和](../density_compensate_check/score.py)对[九组固定试探](../density_small_k/tests.json)逐一复算，均由同一稳态同时满足，无选择风险。[回执](energy.json)中的第 6 号给最小上端。

## 2　独立的符号检查

[旧预算](../density_small_k/PROOF.md)用记号 \(J_{\rm band}=\mathcal E-144\sigma^2+2.88\)。它与相机三角 J 无关。由 \(J_{\rm band}+k\mathcal E\le B_k\) 有
\[
 \mathcal E\le\frac{B_k+144s_2-2.88}{1+k}.
\]
方差上端在分子中是正号。程序复核每个 \(B_k\ge t(b-a^2/(d+tp^2/u))+2.88\)，其中 \(t=(1+k)/(1-\eta)\)、\(u=144-tb>0\)。同一第 6 号 \(k=.06\) 给上端 28.219052134782755，略宽于式 (1)。

早期[归一化预算](../density_outer/combined.json)使用 \(\sigma\le .689262880928201\)，给出 \(\mathcal E\le66.097562625927291\)。式 (1) 使用后续质量证书的更小半径。后者用形式强制性、四阶密度试探和 144 频带的负方向消去获得，不依赖本次能量重算。两个输入的物理模型和高斯比较中心完全相同。该修正没有改变历史回执。

从根目录保留 Python 断言运行

~~~powershell
python -B -X utf8 goal03_dynamic/density_tri_velocity/energy.py
~~~
