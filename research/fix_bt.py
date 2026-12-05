# -*- coding: utf-8 -*-
import sys,shutil,time,os
sys.stdout.reconfigure(encoding='utf-8')
P=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(P,'rb').read(); lines=raw.split(b'\n')
hits=[i for i,l in enumerate(lines) if b'%BT%' in l]
cr0=raw.count(b'\r'); lf0=raw.count(b'\n'); d0=raw.count(b'$'); b0=len(raw)
print('lines with BT:',[i+1 for i in hits],'total',raw.count(b'%BT%'),'cr',cr0,'lf',lf0,'dollars',d0)
for i in hits:
    lines[i]=lines[i].replace(b'%BT%',b'\x60')
out=b'\n'.join(lines)
assert out.count(b'\r')==cr0 and out.count(b'\n')==lf0, (out.count(b'\r'),out.count(b'\n'))
assert out.count(b'%BT%')==0
assert out.count(b'$')==d0
assert len(out)==b0-8*4+8*1, (len(out),b0)
ts=time.strftime('%Y%m%d_%H%M%S'); os.makedirs(r'D:/Users/15272/Desktop/AI4MATH/logs/backups',exist_ok=True)
shutil.copy2(P,r'D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.%s.md'%ts)
open(P,'wb').write(out)
print('FIXED',b0,'->',len(out),'backup',ts)
