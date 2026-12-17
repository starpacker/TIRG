# 053 隔离后的 A 下端、B 逆向分解与共同弱伴随

原三腿启动见证的正号在新的 Gibbs 定价下仍可辨认。A 的两端功率只测制备。
此处考察冻结离散协议下的一个盒，不能据此给出三维标度或稳态方向的结论。

## 被动测度的边界

[053 的 K+1.275](../gibbs_fix/ISSUE.md) 不能作为 K+1 的样本。
原 054、132、214、273、306、338、clock 的经验来源及 .11046 均从这里的依据中删除。
只有 [正确积分](../gibbs_fix/PROOF.md) 在同一全新事件上重新支持角界和 .006 尾，
并经确定性径向和极尾不等式重新支持每个数值后，原表的数值才可用于计算。
原研究编号只用来指明同一组分数或上界的文件位置。
程序调用 law_new.verify() 核对新样本及角界。远场确定性推导须单独随
gibbs_fix 的完整复核一起用，不能由 verify() 的返回值代替。

[rebase.py](rebase.py) 在独立解释器中把 calendar_bound 的导入限制到
新 707 段凸包、.113344、正常分布计算及上述已核对的目标数值。
旧 clock/law.py、clock/counts.csv 和裸 .11046 不参与计算。
[bound_a.py](bound_a.py) 复用 centered 的矩与投影，跳过旧 .006742437 保底。
B 用 [bridge_new.py](bridge_new.py) 的 primary 与 price，跳过旧 .0004406207 保底。
原 reverse 仅调用不含其旧 price0 的系数、全额换核及零方向交叉公式。

## 不同抽样律

* [18](../../goal03r18/THEORY.md) 用 K+2 高斯与 exp(‖x‖²/2−∫x⁴/24) 权重。
  [source.py](source.py) 检查冻结文件和原 2²⁰ 个配分列整数和，
  以独立 15³ 实空间 FFT 比较首末 256 个点，最大偏差 2.67×10⁻¹⁵ 以内。
  Z₂ ∈ (1.273945,1.312916)。对 Q=K+m，配分换算
  Zₘ=Z₂∏ᵢ√[(Kᵢ+m)/(Kᵢ+2)] 是精确行列式恒等式。
  全部乘积平方按有理数核对后，Z₁>.19085>exp(−2.172)，
  .61713520<Z₁․₆<.63601388 覆盖 .54 和 .636055。
  所以只需 18 的 ±a，无需 18 的另三项与 orbit 的独立统计价。
* [weakdual](../weakdual/freeze.md)、[pupil](../pupil/centers.md)、
  [bridge](../bridge/freeze.md)、[weighted](../weighted/freeze.md)
  均先取 K+2 静态高斯。这里对 weakdual 和 pupil 核对首块实、复坐标，
  与显式实 Fourier 生成的最大差不超过 4.45×10⁻¹⁶。
  bridge 的 128 块、两组次序统计和七笔全额转移另由
  [static_bound](../lower_fix/static_bound.py)、[swap](../lower_fix/swap.py) 复核。
* [zero](../zero/freeze.md) 实际调用 [kernel.pair](../orbit/kernel.py)，
  取精度 K+1.6、对数权 .3‖x‖²−∫x⁴/24，配套第二个独立静态高斯分量。
  source.py 对首 256 行两组坐标检查最大差 <6.60×10⁻¹⁶。
  重放原静态对数整数和及保护，τ<.143903、ω<.050109。
  只调用这两个检验，舍弃 σ、旧前缀、命中费和旧投影。
* [22 的连续主动稳态](../cold/REPORT.md) 直接取 K+2.974 且零模平移 .824 的参考高斯，
  保留原比较流条件。全部 352×512 个参考点重新由独立公式核对，最大差
  <4.45×10⁻¹⁶。原随机事件 exp(−9.5)+245 exp(−13)<.000628633 独立列账，
  未将其界代到离散电影。此项只检查 22 这一条，不支持其它经 053 的连续旧界。

## 实际计价与风险

[t4_check.py](t4_check.py) 重放所有用到被动作用量的一步帽误差、
高阶外域矩和极端作用量尾。D=.9 的单步偶、奇二范上包分别为 5.126、6.847
个百万分之一，8、10、12 范上端 55.04、157.94、518.49，远尾费 <2.24×10⁻²¹。
共同弱伴随输入按 64 步均方根取偶 .000132441733382、奇 .000261850750913。
原谱乘子 [check](../weakdual/spectrum/check.py) 为整数二次型固定不等式，
被动尾只经帽误差、[第 48 步传播](../weakdual/spectrum/THERMAL.md)
和 [A 最后 16 步](../adjoint/power_window.md) 进入。
新事件下 N₄₈<.023057585，A 截幅均值费 ≤.106401 个百万分之一，
末端 TV≤3.26155×10⁻⁸，A 二矩上包 .005921729。
[新反向门定价](../weakdual/spectrum/CONDITIONED.md) 后 B 逐步帽 D=1
给停钟归一 E★Y>.0020236057。这里的值还没有变回真实截幅读数或 KL。

|实际复用的事件|失败概率上端|
|---|---:|
|新被动积分，保留原两批全部预留|12808 exp(−17)|
|18 的两个归一端点|2 exp(−9)|
|weakdual 主、尾、补方向、标量|8008 exp(−17)+2 exp(−9)+7616 exp(−18)+32 exp(−13)|
|pupil 主、两批尾及两组方向|6 exp(−10)+4·3·272·8 exp(−18)|
|zero 的 τ、ω|2 exp(−9)|
|weighted 加权同点|exp(−9)|
|bridge 同点两矩、26 列八档、两套全尾|2 exp(−11)+208 exp(−14)+2380 exp(−16)|

合计 <.003058241。bridge 第 1 个未加权均值已不用。
原 F 尾的两列仍需保留，加权同点用了其单副本截幅余项。
若其他下游还需同一组事件，只作一次并集支付。
这张表只覆盖此处部件，尚需最终截幅二矩、上端及其独立事件。
所有推导保留原理想独立静态输入及逐项数值保护条件，
重放种子、文件哈希与局部 FFT 不足以代替全浮点链认证。

## 复算

从仓库根目录运行以下命令。先读新 Gibbs 证明和其覆盖的远尾核验。
verify 的两个输入是已经定价的上端，必须与 m_shift 输出核对。m_shift 输出奇在前。
[分项输出](receipt.txt) 给不取旧保底的七档全部结果。

    python -B -X utf8 goal03r3/gibbs_fix/law_new.py
    python -B -X utf8 goal03r3/weakdual/m_shift.py
    python -B -X utf8 goal03r3/lower_fix/static_bound.py
    python -B -X utf8 goal03r3/lower_fix/swap.py
    python -B -X utf8 goal03r3/source_fix/verify.py

脚本每项开独立解释器，避免新旧作用量混用。
可用 source.py risk 只重算并集。附加独立冷算入口在
[cold_static.py](../weakdual/cold_static.py)，只检查原冻结辅助块重建的一致性。
