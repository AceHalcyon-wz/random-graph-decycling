# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open(r'D:/Users/15272/Desktop/AI4MATH/logs/_tmp_body1668.txt',encoding='utf-8').read()
ledger=r'''| R1668 | (A4) $\lambda^A_{\mathrm{pf}}(k)$ 二阶定律：$\lambda^A_{\mathrm{pf}}=\frac34+\kappa c(d)k^{-1/2}+c_A(d)k^{-1}+O(k^{-3/2})$、$c_A=-c^2[\frac{3}{16}+(\frac38-\frac{\kappa^2}{2})\frac{d-3}{3(d-2)}]$（$d=3$ 精确 $-3/16$，$d=4,5,6$：$-0.2725433/-0.3150650/-0.3405780$）；三源交叉验证（Lagrange 闭式 $k\le200$、独立精确级数 $k\le2000$、$(\cdot)\sqrt k$ 定标）；$k=2000$（$d=3$）残差 $2.0\times10^{-6}$、$k=1600$（$d=4$）残差 $5.7\times10^{-7}$；残差 $k^{-3/2}$ 系数 $+0.184(d=3)/+0.0398(d=4)/-0.047(d=5)/-0.104(d=6)$ 在 $d\approx4.5$ 变号；$R^{\mathrm{pf}}$ 的 $n^{-1/2}$ 系数 $\kappa c\sqrt{d/(d-2)}=1.28114/1.20785/1.16955/1.14574$ | %BT%COMPUTATIONALLY_VERIFIED%BT% ｜ research/r1888_lamA2.py、r1890_lawcheck.py、r1873_mom_asym.py、r1884_d4asym.py |'''
appendix=r'''| R1668 | 见正文（$\lambda^A_{\mathrm{pf}}$ 二阶定律与 $c_A(d)$ 闭式；三源交叉验证与 $A_2=2\kappa c$ 旧值陷阱；残差 $k^{-3/2}$ 系数在 $d\approx4.5$ 变号、$d=4$ 残差在 $k\approx13$ 过零；由 $k=n(d-2)/d$ 得 $R^{\mathrm{pf}}$ 的 $n^{-1/2}$ 主项系数表） | %BT%COMPUTATIONALLY_VERIFIED%BT% ｜ research/r1888_lamA2.py、r1890_lawcheck.py |'''
append=r'''（R1668：$\lambda^A_{\mathrm{pf}}$ 的二阶定律 $\lambda^A_{\mathrm{pf}}=\frac34+\kappa c(d)k^{-1/2}+c_A(d)k^{-1}+O(k^{-3/2})$、$c_A=-c^2[\frac{3}{16}+(\frac38-\frac{\kappa^2}{2})\frac{d-3}{3(d-2)}]$（$d=3$ 精确 $-3/16$）；精确级数到 $k=2000$ 的三源验证；残差 $k^{-3/2}$ 系数 $+0.184(d=3)/+0.0398(d=4)/-0.047(d=5)/-0.104(d=6)$ 在 $d\approx4.5$ 变号；由 $k=n(d-2)/d$ 与 R1662 预算得 $R^{\mathrm{pf}}$ 的 $n^{-1/2}$ 主项 $\kappa c\sqrt{d/(d-2)}$，$d=4$ 为 $1.20785$。）'''
def flat(s):
    return re.sub(r'\s*\n\s*',' ',s.strip())
blocks=[flat(x) for x in (body,ledger,appendix,append)]
names=['body','ledger','appendix','append']
for n,b in zip(names,blocks):
    assert '\n' not in b and '\r' not in b, n
    assert '@' not in b, (n,'at')
body_,ledger_,appendix_,append_=blocks
assert body_.startswith('**R1668（'), body_[:40]
assert append_.startswith('（R1668'), append_[:40]
assert body_.count('$')%2==0, body_.count('$')
assert ledger_.count('|')==4, ledger_.count('|')
assert appendix_.count('|')==4, appendix_.count('|')
out=('\n'+chr(64)*3+'\n').join(blocks)
out=out.replace('%BT%',chr(96))
open(r'D:/Users/15272/Desktop/AI4MATH/research/r1668_text.txt','w',encoding='utf-8',newline='').write(out)
print('blocks',[len(b) for b in blocks])
print('dollars',[b.count('$') for b in blocks])
