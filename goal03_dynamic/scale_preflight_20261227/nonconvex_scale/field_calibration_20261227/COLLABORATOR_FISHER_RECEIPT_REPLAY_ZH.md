# 协作方真实 12×12 判据的独立取证与复算

2026-12-27 20:04 上海时间。已从用户保存的研究文件中定位协作方 18:50 报告对应的原始 TIRG_Fisher_checks.zip（257690 bytes），未依赖聊天摘要推断式 (5)、(8)、(13)、(14)。文件版本与 SHA 已固定；未修改对方工作、未重算任何物理轨迹。

## 1. 核验摘要

- ZIP SHA256: d8933d055752d50e486aaa7f87be0ed81a9dd2f837ecc090f4e63e037f31557a.
- 全部 SHA256SUMS 81 条核验完成。
- 原 verify.py 在隔离解压目录 Python -B、禁止新物理样本下运行：**22/22 checks 与归档 txt 逐字一致；trajectories 0**。
- Verify log SHA256: 65612901c26d395bd29634c64190cc050a0097c77ede24308c9a8208d88d54fb.
- theory/visible.md: 35deba12494523513808e02ea289a51a57621ba98fae9ed16334e8c315ae2a8b
- screen_r3/fixed.md: 48001b53f3822eef79b1a02f6116dc20f8d52faa7a791d2cda45cfd7c7321c8b
- screen_r3/fixed.txt: 6d76dffe917828db9fe223eb8e6aa9092d898b313858d1ac4ba3e9b8954456c0
- cost/budget.md: a1da73afa727aea7e78a69f67b388d0cc8cfb568120e03b437f520396645eca6
- cost/budget.txt: 3134740a7155a1e7428a5c1f407732e9bd18ad16c7e5b7568f13503a5f4c820b
- TIRG_Fisher_screening.md: fe96f04c1916171e07f195177fe89b9303e0fcbc7121d207637d07153140b07c.

这些是对方独立数学程序归档的完整性/可复算 PASS，不是无限维数学形式化证明，也不是固定物理临界 Gate D PASS。

## 2. 原盒条件结论复算

在对方所列同一原 R3 连续主动稳态、原 H_ext=0、g=.02、原五帧与全部上游矩/密度/概率证书条件下，固定脚本实际输出：
- B lower 0.000051003621520903301 nat.
- B upper 0.000141382279397545886 nat（保留原复制统计事件）。
- 无复制统计事件（其余上游条件保留）B upper .000441373149600912593 nat。
- B 29200 independent stationary restarts risk upper .1998509220.
- A 32456 independent stationary restarts risk lower .2000022065.
与对方报告 A 上端 48.119095 μnat 的条件组合给同一物理协议下 A<B。未混用离散 MH、独立共轭场、R3 弱系数或长连续记录。源上游公开原证书入口为 [ca938c0... density_tri_sharp](https://github.com/starpacker/TIRG/tree/ca938c0baba9064417839cfa5b2343be4fcce053/goal03_dynamic/density_tri_sharp) 等对方列出的链。**此处只独立重算了新包标量/代数验收，不重建全部上游 event 或高阶核**。这一固定盒数值不等于 θ>0。

## 3. 已真正接上的演化接口

实际 theory/visible.md 中：
- 切口共享低 x，两侧隐藏独立重抽，两个 auxiliary path 各用同一实际 forward 或 reverse propagation，端点 p,q 互换。
- 各侧条件预测 c 是相反方向低物理 drift 的隐藏均值增量，s 是该侧完整读数给定低 x 的 score，j 是瞬时边缘真实低 current。
- 真正判据是两边 regression residual R_f,R_g、转置差 B_f^T-B_g，以及 j 项；两侧辅助 sqrt 导数差先消除可逆记忆再时间奇投影，式(13)/(14)。

已完成本分支 [5d1df37](https://github.com/starpacker/TIRG/commit/5d1df370ba53dccc6efb999880208dbc9fdc88af) 的共同 balanced arm 表示，保留原 c,s,j 定义，而非把之前 integrated drift matrix proxy 当作同一判据。两方向差确切取消 even-even / odd-odd 项，同一 symmetric gauge 进一步取消隐藏 state conditional score 在 **drift coefficient** 中的直接贡献。下一难题为 actual balanced odd current posterior / full-state score / arm-sign contrast 及 Eq14 normalization；仍未通过 Gate D。 
