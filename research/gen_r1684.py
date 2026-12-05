# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1684_body.txt',encoding='utf-8').read()
ledger=r"""| R1684 | (A4) **长度分辨的环对象分解**：把 $Y_b=\sum_{\lvert c\rvert\in b}X_c$ 按唯一环长度分箱，得精确分解 $\mathrm R_{11}-1=\mathrm A+\mathrm W+\mathrm{Cov}$（同环 + 同长度箱内不同环净额 + 跨长度箱净额），$18$ 点闭合至 $2.4\times10^{-16}$；$\mathrm A$ 由三角块主导且无 $n$ 趋势（$\mathrm A_3/\mathrm A=0.38$ 至 $0.56$），单箱幂律 $d=4$：$p_b=-1.81/-2.05/-2.34/-2.59$（$\ell=3/4/5/6$）、$d=3$：$-1.16/-1.07/-0.90/-0.73$，总指数 $\mathrm A\propto n^{-2.03}$（本批十二点）与 $n^{-1.93}$（R1683 九点）合并为 $-1.9\pm0.1$ 而 $d=3$ 为 $-1.02$（约 $1.0$ 的 $d$-分野）；$\mathrm W$ 符号分裂：$d=4$ $+0.0044\pm0.0014$ vs $d=3$ $-0.0146\pm0.0034$（$d=3$ 同长度不同环净排斥）；**平台是跨长度协方差净额**：$d=4$ 的 $\mathrm{Cov}$ 由 $n=12$ 的 $-0.0509$ 翻正（零点 $n=16.1$）、$n\ge18$ 均值 $+0.0287\pm0.0043$，$\mathrm B-1=\mathrm W+\mathrm{Cov}=+0.0331\pm0.0045$ 与 R1683 的 $\pi=+0.0273\pm0.0029$ 相容（变号点 $15.7$ 对 $16.1$），$d=3$ 的 $\mathrm{Cov}=-0.0274\pm0.0096$ 六点全负；协方差矩阵非秩一（秩一诊断 $q_{bb'}$ 相对散布 $0.79$ 至 $3.0$），$n=48$ 矩阵呈「三角与所有长箱负（$-0.0002$ 至 $-0.0008$）、$\ell\ge4$ 箱之间正（$+0.0001$ 至 $+0.0025$）」$\Longrightarrow$ 三角竞争 + 中长共同丰度两项叠加；据此 (H1) 收窄为固定三角上的单圈扩展计数、(H2) 收窄为跨长度协方差净额，并给三条可检验预言 | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1977_length.py、r1979_length_an2.py、r1980_length_an3.py、r1981_length_an4.py |"""
appendix=r"""| R1684 | 见正文 (i)–(vii)（长度分箱定义与 $Y_b$ 记号；精确分解的推导；十八点逐点残差表；$\mathrm A_b$ 完整谱与单箱幂律拟合（含长箱空箱说明）；$\mathrm W$ 的 $d$-符号分裂逐点表；$\mathrm{Cov}$ 的 $d=4$/$d=3$ 逐点序列与变号点内插；$n=48$ 的 $11\times11$ 协方差矩阵与 $d=3$ 对应矩阵；秩一诊断的定义与逐点相对散布；承载数谱 $(\mathbb E Y_b)$ 全量；对 (H1)(H2) 的收窄与预言 P1–P3；断言 A1–A6） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜logs/r1977_length.json、logs/r1979.log、logs/r1980.log |"""
append=r""" **R1684 推进**：把连通扇区的 $\mathrm R_{11}-1$ 按**唯一环长度分箱**再次精确分解为 $\mathrm R_{11}-1=\mathrm A+\mathrm W+\mathrm{Cov}$（同环对 + 同长度箱内不同环净额 + 跨长度箱净额），十八点闭合至 $2.4\times10^{-16}$。三条新结论：(1) $\mathrm A$ 的主载是三角块而非长环（$\mathrm A_3/\mathrm A=0.38$ 至 $0.56$ 无 $n$ 趋势），单箱指数随 $\ell$ 加深（$d=4$ 的 $-1.81/-2.05/-2.34/-2.59$ 对 $d=3$ 的 $-1.16/-1.07/-0.90/-0.73$），总指数 $-1.9\pm0.1$（$d=4$）对 $-1.02$（$d=3$）给出约 $1.0$ 的 $d$-分野；(2) $\mathrm W$ 的符号在 $d$ 上分裂（$d=4$ 为 $+0.0044\pm0.0014$、$d=3$ 为 $-0.0146\pm0.0034$），即 $d=3$ 的同长度不同环对净排斥；(3) **R1683 的平台 $\pi$ 就是跨长度协方差净额**：$\mathrm{Cov}$ 在 $d=4$ 由 $n=12$ 的 $-0.0509$ 翻正（零点 $n=16.1$，与 R1683 的 $\mathrm B-1$ 变号点 $15.7$ 一致），$n\ge18$ 均值 $+0.0287\pm0.0043$，且 $\mathrm B-1=\mathrm W+\mathrm{Cov}=+0.0331\pm0.0045$ 与 R1683 独立批的 $+0.0273\pm0.0029$ 相容；$d=3$ 的 $\mathrm{Cov}=-0.0274\pm0.0096$ 六点全负，故 $d=3$ 是「慢衰减正项 $\mathrm A$ 被两个负项抵消」的平衡、$d=4$ 是「快衰减正项 + 净正平台」。协方差矩阵非秩一（$q_{bb'}$ 相对散布 $0.79$ 至 $3.0$），$n=48$ 的矩阵呈三角-长箱负、长箱之间正的两项叠加结构，故 (H1) 收窄为固定三角上的单圈扩展计数、(H2) 收窄为跨长度承载数的协方差净额（三角竞争 + 中长共同丰度），并给出三条可检验预言（$d=4$ 与 $d=3$ 的符号必须同时解释、$\mathrm A$ 指数窗口 $[-2.1,-1.8]$ 与 $[-1.2,-0.9]$、三角竞争随三角承载份额下降而减弱）。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1684（'), body[:40]
assert ledger.startswith('| R1684 | (A4'), ledger[:30]
assert appendix.startswith('| R1684 | 见正文'), appendix[:30]
assert ledger.count('|')==4, ledger.count('|')
assert appendix.count('|')==4, appendix.count('|')
assert append.startswith('**R1684 推进**'), append[:20]
open('research/r1684_text.txt','w',encoding='utf-8').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body=%d ledger=%d appendix=%d append=%d'%(len(body),len(ledger),len(appendix),len(append)))
