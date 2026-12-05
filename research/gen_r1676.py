# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1676_body.txt',encoding='utf-8').read()
ledger=r"""| R1676 | (A4) PF 族一阶矩指数率与边缘塔：饱和线上 $\log\mathbb E X_{\mathrm{pf}}=h_{\mathrm{pf}}n+O(1)$，$d=4$ 七点 $h=0.1708\pm0.0005$、$d=3$ 四点 $h=0.3390\pm0.0010$（rms $0.0029$/$0.0028$）；$a\ln n$、$bn^{-1/2}$、$b/n$ 三种前因子修正与纯指数拟合的 rms 不可区分（$0.0014$–$0.0029$），固定 $n^{-1/2}$ 前因子时 rms 抬到 $0.0284$ 被拒 $\Rightarrow$ $\mathbb E X_{\mathrm{pf}}=e^{h_{\mathrm{pf}}n+O(1)}$、过滤代价 $\beta=0.1169(4)/0.0959(3)$、给 (A) 的下界 $c\ge0.171/0.339$；**命题 R1676-B（严格）** $N_{k-j}\le X_k\binom kj\binom{n-k}j\Rightarrow M_{k-j}\le\binom kj\binom{n-k}j/\mathbb E X_{\mathrm{pf}}$（每个固定 $j$ 的边缘 bin 指数小，边缘塔总份额 $o(1)$）；实测 $a_j=\mathbb E X_{\mathrm{pf}}M_{k-j}=1/2.53/5.96/12.7/24.4/42.2/65.3$（$d=4$，$n=36$，$j=0..6$）为多项式级；$j=1$ 对只出现 $(3,3)/(4,4)$（$d=4$）与 $(2,2)/(3,3)$（$d=3$）、$S$ 从不是伪森林、混合比 $79\!:\!21\to62\!:\!38$；剖面形变序参量 $\kappa=2.70$–$2.83$（$d=4$）/$1.23$–$1.29$（$d=3$）无指数漂移，$\mathrm{ratio}\approx\sqrt\kappa p_{\mathrm{peak}}$ 到 $2\%$ $\Rightarrow$ (B) 的指数内容全在 $p_{\mathrm{peak}}\le K$；归约 (B) $\Longleftarrow$ 边缘塔 + 中带准独立性，$K=100$ 即够（Paley–Zygmund 只须绝对常数） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1948_r1676.py、r1949_forms.py、r1947_edge.py、r1946c_moments.py、r1946d_gauss.py、r1946e_edge.py |"""
appendix=r"""| R1676 | 见正文 (i)–(vi)（$h_{\mathrm{pf}}$ 拟合表与四种前因子形式的 rms 对照；命题 R1676-B 的证明与实测/界对照表；$a_j$ 表（$d=3,4$）；$j=1$ 对的型谱与混合比；$\kappa$/$c$/$p_{\mathrm{peak}}$ 表与 $\sqrt\kappa\,p_{\mathrm{peak}}$ 因子分解；归约链与被排除的两条捷径；扫 $k-1$ 尺寸时 $\mathbb E X(k-1)=0$ 的踩坑） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1946b_prof.py、r1946c_moments.py、r1946d_gauss.py、r1947_edge.py、r1948_r1676.py、r1949_forms.py、logs/r1946_gaussfit.json、logs/r1947_edge.json、logs/r1948_fits.json、logs/r1948_bulk.json |"""
append=r""" **R1676 推进**：(B) 现被拆为「边缘塔（命题 R1676-B 已严格解决，$M_{k-j}\le\binom kj\binom{n-k}j/\mathbb E X_{\mathrm{pf}}$，$j=o(n/\log n)$ 上总份额 $o(1)$）」与「中带逐 bin 准独立性 $\sup_{s\le k-J}p_s\le K_{\mathrm{abs}}$」两部分；后者只需绝对常数（$K=100$ 即可经 Paley–Zygmund 给出 $\lesssim7.5\cdot10^{5}/n^{2}$ 的可和界），且已被剖面数据支持（$p_{\mathrm{peak}}=0.62$–$1.75$，$n\le36$）。一阶矩指数律 $h_{\mathrm{pf}}(4)=0.1708\pm0.0005$、$h_{\mathrm{pf}}(3)=0.3390\pm0.0010$ 给出 (A) 的显式下界 $c\ge0.171$/$0.339$，过滤代价 $\beta=0.1169$/$0.0959$ 首次量化。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s)
    s=re.sub(r'  +',' ',s)
    return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1676（')
assert ledger.count('|')==4, ledger.count('|')
assert appendix.count('|')==4, appendix.count('|')
assert ledger.startswith('| R1676 | (A4')
assert appendix.startswith('| R1676 | 见正文')
open('research/r1676_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append),'pipes',ledger.count('|'),appendix.count('|'))
