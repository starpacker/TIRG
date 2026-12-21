# 六次输入的降阶接口

[six_to_low.py](six_to_low.py) 提供 transfer(data, out_scale=10**18)。data 为字典，键是总动量为零的六次立方规范 bytes，值为两个整数，表示原物理系数乘 $10^6\cdot 10^{18}$ 的区间。输入尚未除以 OU 总频率。函数返回同样格式的二至五次字典，整数表示物理系数乘 $10^6\cdot \mathrm{out\_scale}$，不自动扣除旧项。

算子为 $\Pi_{\le 5}(L-A_0)(-A_0)^{-1}$。六次输入先作一次总频率除法，再用[旧槽分组规则](../density_drop/PROOF.md)计算各个允许的 $(a,k)$。在正负系数分开处理端点后用公分母整数累加，最后按给定 out_scale 向外取整。输入中任何不确定性也保留在端点内。

[verify.py](verify.py) 直接对每条输入先选导数位置再选缩并槽，用原整数有序力顶点枚举所有次数不超过五的输出。测试包括原五项、规则间隔选取的六次词、纯零模与重复非零模。对 101 个输入的正负混合区间，以 $10^{18},10^{24}$ 两种输出尺度测试，1388 个输出轨道的直接有理区间均被接口区间包含，见[回执](verified.json)。

~~~powershell
python -B -X utf8 goal03_dynamic/density_drop_add/verify.py
~~~
