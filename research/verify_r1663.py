# -*- coding: utf-8 -*-
import sys, re, collections
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
print('bytes',len(raw),'lines',len(lines),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
txt=raw.decode('utf-8')
print('R1663 count',txt.count('R1663'),'@@@',txt.count('@@@'),'@@',txt.count('@@'))
tit=[(i+1,m.group(1)) for i,l in enumerate(lines) for m in [re.match(r'^\*\*(R\d+)（',l.decode('utf-8'))] if m]
c=collections.Counter(t for _,t in tit)
print('titles',len(tit),'dups',[k for k,v in c.items() if v>1])
print('body L1160 head:',lines[1159].decode('utf-8')[:100])
for i in (1571,1572,1573,2121,2122,2123):
    s=lines[i].decode('utf-8')
    print(i+1,'|',s[:70].replace('\r','<CR>'),'| pipes',s.count('|'))
print('hardstep tail:',lines[1062].decode('utf-8')[-200:])
bad=[(i+1) for i,l in enumerate(lines) if any(ord(ch)<32 and ch not in '\t\r' for ch in l.decode('utf-8'))]
print('bad ctrl lines',bad[:5],len(bad))
print('R1662 count',txt.count('R1662'),'R1661',txt.count('R1661'))
