# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1685_body.txt',encoding='utf-8').read()
ledger=r"""| R1685 | (A4) **环块结构引理与 $A$ 的摊薄分解**：对任意简单环 $T$（长度 $\ell\ge3$）证得 $A\in\mathrm{PF}_k$ 的唯一环为 $T$ 当且仅当 $A=T\sqcup S$、$\lvert S\rvert=k-\ell$、$G[S]$ 是森林且每个分量恰有一条边连到 $T$（严格；穷举 $1,128$ 块与 $610$ 加 $48$ 个三角专项全部相等、差 $0$）$\Longrightarrow$ $X_T$ 是**附着森林计数**；由此得精确分解 $A=\sum_b\mathrm{share}_b^2\rho_b=\bar\rho/N_{\mathrm{eff}}$（$N_{\mathrm{eff}}=1/\sum_b\mathrm{share}_b^2$），$d=4$ 的 $A\propto n^{-1.878\pm0.096}$ 分解为块内摊薄 $-1.262\pm0.075$ 与长度类扩散 $-0.615\pm0.035$（摊薄占 $67\$），$d=3$ 的 $-0.909\pm0.040$ 分解为 $-0.358$ 与 $-0.551$（扩散占 $61\$）；三角数 $T_3=O(1)$（$d=4$ 约 $4.5$、$d=3$ 约 $1.33$）而承载三角数 $\mathbb E K_3$ 在 $d=4$ 以 $n^{+0.417}$ 增长、$d=3$ 恒定，承载比 $K_3/T_3$ 升到约 $1$；块大小色散 $\mathrm{cv}_3^2\le0.28$ 且无 $n$ 趋势 $\Longrightarrow$ (H1) 的机制是摊薄而非重尾聚集，硬核收窄为 $(H_1')$ 显著 bin 的 $\rho_b$ 一致界 | `COMPUTATIONALLY_VERIFIED`｜research/r1983_carriers.py、r1984_check_lemma.py、r1986_check_lemma2.py、r1987_final.py、r1989_neff.py |"""
appendix=r"""| R1685 | 见正文 (i)–(vii)（结构引理的陈述与双向证明；三段穷举验证的规模与零差表；$\mathrm{share}_b$、$\rho_b$、$N_{\mathrm{eff}}$、$\bar\rho$ 的定义与恒等式推导；$d=4$/$d=3$ 的 $N_{\mathrm{eff}}$ 与 $\bar\rho$ 逐点表与指数拟合；三角数 $T_3$、承载三角数 $\mathbb E K_3$、承载比与三角类指数；$\mathrm{cv}_3^2$ 逐点序列；显著 bin 的 $\rho_b$ 最大值；对 (B1) 的收窄与下一轮解析目标；断言 A1–A6） | `COMPUTATIONALLY_VERIFIED`｜logs/r1983.log、logs/r1984_lemma.json、logs/r1986_lemma2.json、logs/r1987_final.json、logs/r1989_neff.json |"""
append=r"""**R1685 推进**：把 (H1)（$\mathrm R_{11}-1$ 中同环项 $\mathrm A$ 的衰减机制）从「黑箱指数」推进到**可计数形式**。三条新结果：(1) **结构引理（严格）**：对简单图 $G$ 中任意长度 $\ell\ge3$ 的简单环 $T$，$A\in\mathrm{PF}_k$ 的唯一环恰为 $T$ 当且仅当 $A=T\sqcup S$、$\lvert S\rvert=k-\ell$、$G[S]$ 是森林且每个连通分量恰有一条边连到 $T$（两端均有证明），从而 $X_T$ 是**附着森林计数**；穷举验证 $1,128$ 个块（$n=12,15,18$）与三角专项的 $610$ 个非零块加 $48$ 个零块全部与枚举器块表相等（差 $0$）。(2) **精确因子分解**：$A_b=\mathrm{share}_b^2\rho_b$（$\mathrm{share}_b=\mathbb E Y_b/\mathbb E X_1$、$\rho_b=\mathbb E S_{2,b}/(\mathbb E Y_b)^2$），于是 $A=\sum_b\mathrm{share}_b^2\rho_b=\bar\rho/N_{\mathrm{eff}}$，其中 $N_{\mathrm{eff}}=1/\sum_b\mathrm{share}_b^2$ 是有效环长类数、$\bar\rho$ 是块内平均超量；$d=4$ 的 $A\propto n^{-1.878\pm0.096}$ 因此精确分解为「每类摊薄 $-1.262\pm0.075$」（占 $67\$）加「长度类扩散 $-0.615\pm0.035$」，$d=3$ 的 $-0.909\pm0.040$ 则是 $-0.358$ 加 $-0.551$（扩散占 $61\$）——这是 $d=4$ 与 $d=3$ 衰减率差约 $1.0$ 的来源。(3) **机制否证**：块大小色散 $\mathrm{cv}_3^2$ 在两组 $d$ 上都无 $n$ 趋势（$d=4$ 为 $0.14$ 至 $0.28$、$d=3$ 为 $0.05$ 至 $0.19$），故 (H1) 不是重尾或块内聚集机制；(H1) 因此改述为 $(H_1')$ 显著 bin 的 $\rho_b$ 一致界（实测 $\le0.95$）加 $(H_2)$ 平台 $\pi$ 的图级来源，下一轮主攻方向是沿结构引理用 R1662 的标记 EGF 求 $\mathbb E X_T$ 的首项。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1685（'), body[:40]
assert ledger.startswith('| R1685 | (A4'), ledger[:30]
assert appendix.startswith('| R1685 | 见正文'), appendix[:30]
assert ledger.count('|')==4, ledger.count('|')
assert appendix.count('|')==4, appendix.count('|')
assert append.startswith('**R1685 推进**'), append[:20]
open('research/r1685_text.txt','w',encoding='utf-8').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body=%d ledger=%d appendix=%d append=%d'%(len(body),len(ledger),len(appendix),len(append)))
