# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read().decode('utf-8')
L=raw.split('\n')
for pat in ['R^{\\mathrm{pf}}','0.2107','0.2037','\\lambda_{\\mathrm{pf}}','\\lambda_{\\mathrm{CM}}','J/(U','U_n\\pi','R806-A','3.75','3.578','1.1875']:
    hits=[i+1 for i,l in enumerate(L) if pat in l]
    print('PAT',repr(pat),'count',len(hits),'first',hits[:10])
for pat in ['J/(U','R^{\\mathrm{pf}}','1.1875']:
    for i,l in enumerate(L):
        if pat in l:
            j=l.find(pat); print('\n===',pat,'line',i+1,'::',l[max(0,j-400):j+400]); break
