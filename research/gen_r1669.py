# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open(r'D:/Users/15272/Desktop/AI4MATH/logs/_tmp_body1669.txt',encoding='utf-8').read()
ledger=r'''| R1669 | (A4) $R_j$ 三阶渐近定理：$R_j=1+A_jt+B_jt^2+C_jt^3+O(t^4)$，$C_1=\kappa c[\frac{1}{2(d-1)}+\frac{\kappa^2(d-3)^2}{18(d-1)(d-2)}]$、$C_2=\kappa c[-\frac{3d-11}{2(d-1)}+\frac{\kappa^2(d-3)^2}{9(d-1)(d-2)}]$，$\lambda^A_{\mathrm{pf}}$ 的 $k^{-3/2}$ 系数 $\kappa c[\frac{13-3d}{8(d-1)}+\frac{\kappa^2(d-3)^2}{18(d-1)(d-2)}]$（$d=3..8$：$+0.18492/+0.03991/-0.04744/-0.10415/-0.14367/-0.17271$），变号点 $d_*=4.4004$（更正 R1668(iii) 的 $d\approx4.5$）；关键新量 $h_2=(11d^2-57d+72)/(36(d-1)(d-2))$、$c_4=(d+1)d(d-2)/(8(d-1)^3)$；$\Gamma$ 修正须写成相对修正 $i(i+1)/(8k)$，否则 $d=3$ 的 $C_1$ 偏 37% | %BT%COMPUTATIONALLY_VERIFIED%BT% ｜ research/r1896_c32.py、r1895_c32fix.py、r1894_d3big.py、r1897_extra.py |'''
appendix=r'''| R1669 | 见正文（三阶渐近定理与 $C_1,C_2,c_{3/2}$ 闭式；$h_2$ 与 $c_4$ 的推导；$\Gamma$ 修正的相对形式 $i(i+1)/(8k)$ 与「绝对修正漏 $s_1^{(0)}$」的记账错误；$d_*=4.4004$ 与 $C_2$ 变号点 $3.6764$） | %BT%COMPUTATIONALLY_VERIFIED%BT% ｜ research/r1896_c32.py、r1897_extra.py |'''
append=r'''（R1669：$R_j$ 的三阶渐近定理 $R_j=1+A_jt+B_jt^2+C_jt^3+O(t^4)$，$C_1=\kappa c[\frac{1}{2(d-1)}+\frac{\kappa^2(d-3)^2}{18(d-1)(d-2)}]$、$C_2=\kappa c[-\frac{3d-11}{2(d-1)}+\frac{\kappa^2(d-3)^2}{9(d-1)(d-2)}]$，故 $\lambda^A_{\mathrm{pf}}=\frac34+\kappa ct+c_At^2+c_{3/2}t^3$ 的 $c_{3/2}=\kappa c[\frac{13-3d}{8(d-1)}+\frac{\kappa^2(d-3)^2}{18(d-1)(d-2)}]$（$d=3..8$：$+0.18492/+0.03991/-0.04744/-0.10415/-0.14367/-0.17271$）；新量 $h_2=(11d^2-57d+72)/(36(d-1)(d-2))$、$c_4=(d+1)d(d-2)/(8(d-1)^3)$；变号点 $d_*=4.4004$ 更正 R1668(iii) 的 $d\approx4.5$；记账更正：$\Gamma$ 修正必须用相对形式 $i(i+1)/(8k)$（用绝对 $s_1^{(i)}$ 时 $b_2$ 须含 $s_1^{(0)}$，漏之则 $d=3$ 的 $C_1$ 偏 37%）。）'''
def flat(s):
    return re.sub(r'\s*\n\s*',' ',s.strip())
blocks=[flat(x) for x in (body,ledger,appendix,append)]
names=['body','ledger','appendix','append']
for n,b in zip(names,blocks):
    assert '\n' not in b and '\r' not in b, n
    assert '@' not in b, (n,'at')
body_,ledger_,appendix_,append_=blocks
assert body_.startswith('**R1669（'), body_[:40]
assert append_.startswith('（R1669'), append_[:40]
assert body_.count('$')%2==0, body_.count('$')
assert ledger_.count('|')==4, ledger_.count('|')
assert appendix_.count('|')==4, appendix_.count('|')
out=('\n'+chr(64)*3+'\n').join(blocks)
out=out.replace('%BT%',chr(96))
open(r'D:/Users/15272/Desktop/AI4MATH/research/r1669_text.txt','w',encoding='utf-8',newline='').write(out)
print('blocks',[len(b) for b in blocks])
print('dollars',[b.count('$') for b in blocks])
