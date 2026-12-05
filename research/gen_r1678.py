# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1678_body.txt',encoding='utf-8').read()
ledger=r"""| R1678 | (A4) 重叠谱的中心/翼部质量分解把 (B) 归约为**单侧**不等式：令中心集 $C=\{s:M_s<w_s\}$、翼部 $W=\{s:M_s\ge w_s\}$，$\rho_C=\sum_CM_s$、$\rho_W=\sum_WM_s$，则恒等式 $\mathrm{ratio}-1=\rho_W-(1-\rho_C)$ 与自动半界 $\rho_C<\sum_Cw_s\le1$ 给出 $\mathrm{ratio}<1+\rho_W$，故 $(B)$（$\mathrm{ratio}\le K$）$\iff$ 翼部质量有界 $\rho_W\le K-1$（$K=2$ 只需 $\rho_W\le1$）——中心区的大型负贡献自动计入、证明压力全在正相关 bin 上。实测：简单图 $d=4$（$n=12$–$36$）$\rho_W=0.6103/0.5815/0.4038/0.6311/0.4812/0.5444/0.5258$、$\rho_C=0.4523/0.4750/0.6471/0.4127/0.5618/0.4931/0.5127$；$d=3$（$n=12/16/20/24$）$\rho_W=0.5819/0.3698/0.3439/0.3505$、$\rho_C=0.4234/0.6368/0.6635/0.6560$；CM 侧 12 点 $\rho_C\equiv0$、$\rho_W=\mathrm{ratio}=1.1679$–$2.0512$（$K_{\mathrm{CM}}\approx3.05$）$\Rightarrow$ $K=2$ 的余量来自「翼部质量本身只有约 $0.5$ 且被中心洞近似全额补偿」，不是残差小。翼部分层：$\lvert t\rvert>2$ 质量 $d=4$ 为 $0.2560/0.1643/0.4038/0.2820/0.2900/0.2209/0.2672$（均值 $0.269$）、$d=3$ 为 $0.0167/0.0522/0.1057/0.0386$；$\lvert t\rvert>3$ 为 $d=4$ 的 $0.037$–$0.103$、$d=3$ 的 $0.004$–$0.017$ $\Rightarrow$ 翼部一半以上在近中带，远带是唯一可能失控区（指数小的 $w_s$ 乘指数大的 $p_s$，质量加权后仍为 $O(0.1)$）。**$d=5$ 新测点**：饱和线 $k=5n/8$ 上 $n=56$（$k=35$，$G=60$，失败 $0$）仅 $2$ 事件、$\mathbb EX_{\mathrm{pf}}=0.0333$；与 $n=32/40/48$ 的 $0.055/0.075/0.050$ 合并得 $\ln\mathbb EX_{\mathrm{pf}}/n=-0.0906/-0.0648/-0.0624/-0.0607$，$n\ge40$ 加权 $-0.0634\pm0.0048$，与 $h(5)-\beta(4)=0.059236-0.1169=-0.0577$ 差 $1.2\sigma$ $\Rightarrow$ **$\beta(5)=0.1226\pm0.0048$、过滤惩罚近似 $d$-无关**（$\beta_3=0.0959$、$\beta_4=0.1169$），$d=5$ PF 族一阶矩确实指数消失（非有限尺寸效应），$d=6$ 三点零事件（$400$ 图，上界 $0.015/0.025/0.038$）不变 | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1953_wing.py、r1943b_cliff3.py、r1950_gauss2.py |"""
appendix=r"""| R1678 | 见正文 (i)–(v)（中心/翼部恒等式与自动半界的推导；$\rho_C,\rho_W$ 两侧全表（简单 $d=3/4$、CM 12 点）；$\lvert t\rvert>2$ 与 $\lvert t\rvert>3$ 的翼部分层质量表；$d=5$ 的 $n=32/40/48/56$ 一阶矩序列与 $\ln\mathbb EX/n$ 加权、$\beta$ 的 $d$-无关性检验与 $d=6$ 零事件上界；对 $(B)$ 的近中带/远带攻击面与 R1676-B 边缘塔的推广需求；断言清单 (1)–(5)） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1953_wing.py、r1950_gauss2.py、r1951_cm_shape.py、logs/r1953_wing.json、logs/r1943b_cliff3.json |"""
append=r""" **R1678 推进**：$(B)$ 被归约为**单侧**翼部质量不等式 $\rho_W\le K-1$（恒等式 $\mathrm{ratio}-1=\rho_W-(1-\rho_C)$ 加自动半界 $\rho_C<1$），实测简单图 $\rho_W=0.34$–$0.63$；$K=2$ 的余量来自翼部质量只有约 $0.5$ 而非残差小；$d=5$ 一阶矩加 $n=56$ 点后 $\ln\mathbb EX/n=-0.0634\pm0.0048$，与 $h(5)-\beta(4)$ 预言 $-0.0577$ 在 $1.2\sigma$ 内 $\Rightarrow$ **过滤惩罚 $\beta$ 近似 $d$-无关**（$0.0959/0.1169/0.1226$），$d=5$ PF 族一阶矩指数消失。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1678（')
assert ledger.count('|')==4 and appendix.count('|')==4, (ledger.count('|'),appendix.count('|'))
assert ledger.startswith('| R1678 | (A4') and appendix.startswith('| R1678 | 见正文')
open('research/r1678_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append))
