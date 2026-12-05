# -*- coding: utf-8 -*-
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
L=raw.split(b'\n')
def show(pref,n=1,after=0):
    p=pref.encode('utf-8')
    idx=[i for i,l in enumerate(L) if l.startswith(p)]
    print('### anchor',pref,idx and (idx[0]+1))
    for i in idx[:n]:
        for j in range(i,min(len(L),i+1+after)):
            print('[%d]'%(j+1),L[j].decode('utf-8')[:900])
show('**R1661（',1,0)
show('| R1661 | (A4',1,0)
show('| R1661 | 见正文',1,0)
# hardstep block: print tail 6 lines up to next section
i=[i for i,l in enumerate(L) if l.startswith('- **剩余硬步**'.encode())][0]
print('### hardstep line',i+1,'len',len(L[i]))
for j in range(i,min(len(L),i+9)):
    print('[%d]'%(j+1),L[j].decode('utf-8')[-700:])
print('### last lines of file')
for j in range(len(L)-4,len(L)):
    print('[%d]'%(j+1),L[j].decode('utf-8')[:300])
print('CR',raw.count(b'\r'),'LF',raw.count(b'\n'),'bytes',len(raw))
