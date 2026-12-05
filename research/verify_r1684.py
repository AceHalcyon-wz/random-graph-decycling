# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
MD='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
L=raw.split(b'\n')
print('bytes',len(raw),'LF',len(L)-1,'CR',raw.count(b'\r'),'tabs',raw.count(b'\t'))
txt=raw.decode('utf-8')
print('dollars',txt.count('$'),'odd',txt.count('$')%2,'ctrl',sum(1 for c in txt if ord(c)<32 and c not in '\n\r\t'),'@@',txt.count('@@'))
ids=re.findall(r'^\*\*(R\d+)（',txt,re.M)
print('titles',len(ids),'unique',len(set(ids)),'max',max(ids,key=lambda x:int(x[1:])))
print('R1684 count',txt.count('R1684'))
for i,l in enumerate(L):
    s=l.decode('utf-8')
    if s.startswith('**R1684（'): print('body line',i+1,'len',len(s))
    if s.startswith('| R1684 | (A4'): print('ledger line',i+1,'len',len(s),'pipes',s.count('|'))
    if s.startswith('| R1684 | 见正文'): print('appendix line',i+1,'len',len(s),'pipes',s.count('|'))
    if s.startswith('- **剩余硬步**'): print('hardstep line',i+1,'len',len(s),'R1684 in it',('R1684' in s))
# neighbor sanity: body line should follow R1679 body line
