# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1681_body.txt',encoding='utf-8').read()
ledger=r"""| R1681 | (A4) **PF 集的分量谱与环长谱**：定理 A（严格）$G[A]$ 存在全出度 $1$ 的边定向 $\iff\mathrm{pf}(A)$，见证数恰为 $2^{c(A)}$（$e(A)=\lvert A\rvert$ 由定向自动蕴含，无需附加条件）；由此否证置换与环覆盖口径（纯环并型份额 $1.83\%$ 降到 $5.8\times10^{-6}$、单图加权环覆盖计数恒 $0$，因典型 $\mathrm{pf}$ 集有 $47\%$ 至 $66\%$ 顶点落在森林上）；简单侧分量谱 $9$ 点：份额 $m=1$ 由 $0.961$ 降到 $0.823$、$\bar c$ 由 $1.039$ 升到 $1.187$、$W/X_{\mathrm{pf}}=2.078$ 至 $2.394$，$m\ge2$ 份额由 $0.039$ 升到 $0.108$（$d=4$）与 $0.065$ 升到 $0.177$（$d=3$），与 R1621 混合因子 $0.683$ 同向；严格夹逼 $2X_{\mathrm{pf}}\le W\le2^{k/3}X_{\mathrm{pf}}$；剥叶环长谱 $\bar\ell=4.23$ 至 $5.37$（$d=4$）与 $4.64$ 至 $6.04$（$d=3$）、森林份额升到 $0.664$、精确边界恒等式 $\partial A=(d-2)k=d\lvert B\rvert$；CM 对照 $7$ 点：份额 $m=1$ 仅 $0.460$ 至 $0.596$、$\bar c=1.490$ 至 $1.714$、$W/X=3.202$ 至 $3.903$、$\bar\ell=2.88$ 至 $4.44$，$\ell\le2$ 占 $0.278$ 至 $0.475$ $\Rightarrow$ 简单性通道在集合结构层的定量读法 | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1963_cdist.py、r1963b_cyclen.py、r1964_cm_cdist.py、r1964b_cm_cyclen.py |"""
appendix=r"""| R1681 | 见正文 (i)–(viii)（定理 A 的完整证明与"全出度 1 自动蕴含 $e(A)=\lvert A\rvert$"的要点；置换口径的否定数据：单图加权环覆盖计数 $0$、纯环并份额序列；简单侧 $9$ 点分量谱全表（#pf、$\bar c$、份额 $m=1$、$W/X_{\mathrm{pf}}$、$m=3,4$ 尾巴）；$W$ 夹逼的推导；剥叶算法与环长分布原始计数表；森林质量份额；CM $7$ 点对照全表与 $\ell\le2$ 份额；二阶矩交叠三分类纲领；脚本、日志与 json 清单） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜logs/r1963_cdist.json、logs/r1963b_cyclen.json、logs/r1964_cm_cdist.json、logs/r1964b_cm_cyclen.json |"""
append=r""" **R1681 推进**：给出定理 A（严格）——$G[A]$ 存在全出度 $1$ 的边定向 $\iff$ $\mathrm{pf}(A)$，见证数恰 $2^{c(A)}$，且 $e(A)=\lvert A\rvert$ 无需附加；据此排除环覆盖与永久式口径（纯环并型份额 $1.83\%$ 降到 $5.8\times10^{-6}$，典型 $\mathrm{pf}$ 集有 $47\%$ 至 $66\%$ 顶点在森林上）；实测简单侧分量谱（$9$ 点，$4.0\times10^5$ 个集）：$m=1$ 份额 $0.961$ 降到 $0.823$、$\bar c$ 从 $1.039$ 升到 $1.187$，$m\ge2$ 份额 $0.039$ 升到 $0.108$（$d=4$）与 $0.065$ 升到 $0.177$（$d=3$），与 R1621 的 $0.683$ 混合因子同向；得到严格夹逼 $2X_{\mathrm{pf}}\le W\le2^{k/3}X_{\mathrm{pf}}$（实测 $2.08$ 至 $2.39$）把指数率问题转移到带权计数；剥叶环长谱显示简单侧典型形态是"短环加约 $2/3$ 森林"（$\bar\ell=4.2$ 至 $6.0$），且每个 $\mathrm{pf}$ 集满足边界恒等式 $\partial A=(d-2)k=d\lvert B\rvert$；CM 对照（$7$ 点）显示简单性把多分量与 $1/2$ 短环同时消灭（份额 $m=1$ 仅 $0.46$ 至 $0.60$、$\ell\le2$ 占 $0.28$ 至 $0.48$），为 R1675 的简单性通道补上集合结构层读法；下一步：(B) 按环-环、森林-森林、混合三类交叠分解，森林用 Cayley 型生成森林计数、环用短环谱控制。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1681（')
assert ledger.count('|')==4 and appendix.count('|')==4, (ledger.count('|'),appendix.count('|'))
assert ledger.startswith('| R1681 | (A4') and appendix.startswith('| R1681 | 见正文')
open('research/r1681_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append))
