# 对八阶传回六阶增量的第三个六阶试探

原三维物理生成元下，四次阻尼更新把本项六阶负一阶残差上端压到 .000014918 微单位。相应的低阶、七阶和八阶传递仍须保留。

## 恒等式和计算对象

令 $H_0$ 为正比较 OU 算子，$\mathcal B=D\cdot\nabla H_0^{-1}(1-\gamma)$。[第三轮八阶试探](../density_oct/action3.json) 记作 $x_8$。这里的唯一输入是[传回六阶的表](../density_eight_six/checked.json)
$$
 G=\Pi_6\mathcal B x_8.
$$
下标 6 表示比较 Wick 次数。对任意六阶试探 v，实际稳态下 $\mu LH_0^{-1}v=0$，所以
$$
 \mu G=\mu\Pi_{2:5}\mathcal Bv+
 \mu(G+\Pi_6\mathcal Bv-v)+
 \mu\Pi_7\mathcal Bv+\mu\Pi_8\mathcal Bv.
$$
合并时要把 G 替换掉。其他已有六阶残差、八阶自身残差、八阶直接传往四五七阶的项均未纳入此表。特别是最后一项 $\Pi_8\mathcal Bv$ 未在本目录内支付。此前的两次六阶试探不再加入输入。

[third.py](third.py) 在 $10^{18}$ 微单位格上取 $v_0$ 为 G 的区间中点，依次对 $j=0,1,2,3$ 直接调用[六阶有符号作用](../density_middle/run6.py)，用残差格中点 $z_j$ 更新
$$
 v_{j+1}=v_j+\lfloor 4z_j/5\rfloor.
$$
[最终试探](trial.gz) 给精确整数，按小端 8s16s 排列，前六字节为规范词，末十六字节为有符号整数。读回该试探独立代入，逐行相加原 G 半径和生成元舍入半径。不存在对收敛极限或中间四轮试探误差的假设。原生实现及商余保护见[已有核验](../density_middle/PROOF.md)。[六阶残差](residual.gz) 用小端 6s2x16sQQ，在相同格上给中点、半径和一个行标志。

## 跨阶结果

|分量|输出轨道数|负一阶范上端|
|---|---:|---:|
|[原六阶源](../density_eight_six/checked.json)|165966|.626216|
|[代回六阶残差](checked.json)|165966|.000014918|
|[二至五阶增量](returned.json)|11591|.142875|
|[七阶增量](rise.json)|2361188|.023923|

价格均以 $10^{-6}$ 为单位。用[既有密度能量上端](../density_high/summary.json)中 144 这一行，本层六阶残差的真实均值绝对值小于 .000185701 微单位。[低阶表](returned.json.gz) 为 [lower.py](lower.py) 调用[有理降阶](../density_drop_add/six_to_low.py)的增量，十六进制词后为 $10^{28}$ 格上下端。若继续消元，再产生的高斯中心约为 $+.091754492$。该常数在低阶表内，不得重复计入。

[rise.py](rise.py) 只对本次 v 计算[七阶增量](../density_seven/rank.c)。每个导数槽 i 用球内无序对 $u+w=i$ 替换，乘 $(1+\mathbf1_{u\ne w})(-90u\cdot w-206)/500$，输入先除六阶总频率。aug7 是 94,447,520 字节的小端 7sx16sQQ 流，与 out7 同格式，按规范词匹配，不能假定行序相同。每条含七字节规范词、填充、中点、半径及更新次数。共 29,527,545 条传递，最大半径 446 格。

## 逐位置有理核验

[verify.py](verify.py) 对每个输出阶数选择最大绝对端点的词和纯零词，固定原始目标 J。枚举不同的新腿多重集 T 及同动量的旧槽多重集 A，令 $a=|A|,\ k=|T|$。检查 $1\le a\le4,\ a+k\le4,\ 6-a+k=|J|$，源词为 $P=(J-T)\cup A$。标号删槽数 $\prod_i\binom{m_i(P)}{m_i(A)}$ 乘轨道比 $o(J)/o(P)$。逐个选择 A 中的导数位置，其他旧槽各付协方差，反转相应动量并和 T 一起代入常数、线性、二次点积或三次原核。排列因子为 $(a+k-1)!/\prod_i m_i(T)!$，不能再乘从 J 选出 T 的位置数。以整数公分母计算并补总频率分母，最后向外取至 $10^{44}$ 格。六阶还直接加入初始区间并减去 v。[12 个定向结果](inverse.json) 均被原区间包含。此检查不生成轨迹，不接触确认数据。

从仓库根只读复算如下。若需要在另一临时目录新建 aug7，在第三条加 --export，已有同名文件时拒绝覆盖。此项只重建中间流，持久化结果保持不变。

~~~powershell
python -B -X utf8 goal03_dynamic/density_third/third.py
python -B -X utf8 goal03_dynamic/density_third/lower.py
python -B -X utf8 goal03_dynamic/density_third/rise.py $work
python -B -X utf8 goal03_dynamic/density_third/verify.py $work
~~~
