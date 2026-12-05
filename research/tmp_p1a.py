# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read(); lines=raw.split(b'\n')
hits=[(i+1,l.decode('utf-8','replace')) for i,l in enumerate(lines) if 'P1a' in l.decode('utf-8','replace')]
print('total:',len(hits))
for i,t in hits[:10]:
    print('---',i,len(t)); print(t[:600])
