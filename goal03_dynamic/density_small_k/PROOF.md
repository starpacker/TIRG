# 小 k 联合预算的直接平方

对原三维连续稳态，\(J=\mathcal E-144\sigma^2+144(.02)\) 的上端由 7.692626 降至
5.251418。该估计可与原稳态生成元负频投影合用。它本身不决定完整五帧读出符号。

沿用[独立复核](../density_compensate_check/REVIEW.md)和[谱预算](../density_high/REPORT.md)。
取 \(R=144,\ C=1.02,\ Q=b+\eta H-V\succeq0,\ b=43.278024329371240,\ \eta=.632310375\)。
对真实密度 \(\rho\)，\(\gamma\rho=1,\ \sigma^2=\|\rho-1\|^2,\
Q(\rho,\rho)=b(1+\sigma^2)-(1-\eta)\mathcal E\)。
给定 \(k\ge0\)，取 \(t=(1+k)/(1-\eta),\ u=R-tb>0\)。于是
\[
 J+k\mathcal E=R(C-1)+tb-u\|\rho-1\|^2-t Q(\rho,\rho).
\]
用任意多项式 \(g,\psi\)，定义 \(P=Qg+L\psi,\ a=\gamma P,\ p^2=\|P-a\|^2,\ d=Q(g,g)\)。
由稳态，\(a=Q(\rho,g)-\langle\rho-1,P-a\rangle\)。因此令
\(z=a/(d+t p^2/u)\)，直接展开有
\[
 J+k\mathcal E+
 u\|\rho-1+tz(P-a)/u\|^2+t Q(\rho-zg,\rho-zg)
 =R(C-1)+t(b-az).
\]
两项非负，舍去得到上界。这里完全消去了未知 \(\sigma\)。
若以同一基向量组参数化两多项式，\(a=\ell^\top x,\ d=x^\top D x,\ p^2=x^\top Sx\)，
可直接取 \((D+tS/u)^{-1}\ell\) 搜索提议。
[fit.py](fit.py) 的浮点结果只用于选向量，固定的[有理试探](tests.json)在
[direct.py](direct.py) 中按原 Wick 图的标量展开核对，不需证明试探最优。

在仓库根执行 python -B -X utf8 goal03_dynamic/density_small_k/direct.py。
[回执](checked.json) 的键为 \(100k\) 取 0 至 16 间的偶数。
budget 为联合上端，center_norm_upper 为 \(tz(P-a)/u\) 的二范上端。
z_upper 仅供查阅，若使用等式须按上式取精确有理 z。
更大 k 可沿用原[分段上界](../density_compensate/energy.json)。
没有新增抽样、确认集读取、初态或步长近似，没有更改重开与验收条件。
