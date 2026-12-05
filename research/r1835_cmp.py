# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
exec(open('research/r1832_pred.py').read().split('def fin(')[0].split("res={}")[0])
la,ld=series_marked(4,20)
mc=json.load(open('logs/r1835_brute.json'))
print('%3s | %-22s | %-22s | %-16s'%('k','loops MC/EGF/dev','dbl MC/EGF/dev','sum MC/EGF'))
for k in sorted(mc,key=int):
    m=mc[k]; loops=l=la[int(k)]; dbl=ld[int(k)]
    print('%3s | %.5f %.5f %+.4f | %.5f %.5f %+.4f | %.4f %.4f'%(k,m[1],loops,m[1]-loops,m[2],dbl,m[2]-dbl,m[1]+m[2],loops+dbl))
print()
print('Ppf MC vs R1654 table: k=8 MC %.5f vs U(n=12)=0.4894 ; k=14 %.5f vs U(n=21)=0.2030'%(mc['8'][0],mc['14'][0]))
