# -*- coding: utf-8 -*-
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read().decode('utf-8')
for pat in ['0.2107','ratio_{\\mathrm{pf}}','二阶矩探针','ratio_F']:
    print('=== %s: %d hits'%(pat,raw.count(pat)))
    for m in list(re.finditer(re.escape(pat),raw))[:4]:
        s=max(0,m.start()-260); e=min(len(raw),m.end()+260)
        print('  ...',raw[s:e].replace('\n',' '),'...')
