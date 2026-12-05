# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read().decode('utf-8')
L=raw.split('\n')
for pat in ['2.1170','1.7551','e^{3/4}','lambda^A_{\\mathrm{pf}}','lambda^{\\mathrm{AB}}_{\\mathrm{pf}}','R^{\\mathrm{pf}}_\\infty','3/4','R1661','lambda^A_{\\mathrm{cond}}']:
    hits=[(i+1,l[:0]) for i,l in enumerate(L) if pat in l]
    print('PAT',pat,'count',len(hits),'lines',[h[0] for h in hits][:12])
# short excerpts for the most relevant
import re
for pat in ['2.1170','e^{3/4}','lambda^A_{\\mathrm{pf}}']:
    for i,l in enumerate(L):
        if pat in l:
            j=l.find(pat); print('---',pat,'line',i+1,':',l[max(0,j-260):j+260]); break
