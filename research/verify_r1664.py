# -*- coding: utf-8 -*-
import sys,re,collections
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
print('bytes',len(raw),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
lines=raw.split(b'\n')
txt=raw.decode('utf-8')
print('R1664 count',txt.count('R1664'),'R1663 count',txt.count('R1663'))
print('ATATAT',txt.count('@@@'),'ATAT',txt.count('@@'))
titles=re.findall(r'^\*\*(R\d+)（',txt,flags=re.M)
print('titles',len(titles),'dup',[k for k,v in collections.Counter(titles).items() if v>1])
print('first/last',titles[0],titles[-1])
bl=[l for l in lines if l.startswith('**R1664（'.encode())]
print('body lines',len(bl),[len(x.decode('utf-8')) for x in bl])
for x in bl:
    s=x.decode('utf-8'); print('  dollars',s.count('$'),'parity',s.count('$')%2==0)
led=[l for l in lines if l.startswith('| R1664 | (A4'.encode())]
app=[l for l in lines if l.startswith('| R1664 | 见正文'.encode())]
print('ledger',len(led),[x.decode('utf-8').count('|') for x in led])
print('appendix',len(app),[x.decode('utf-8').count('|') for x in app])
idx=[i for i,l in enumerate(lines) if b'R1664' in l]
print('lines with R1664',[(i+1,len(lines[i].decode('utf-8'))) for i in idx])
bad=[ch for ch in txt if ord(ch)<32 and ch not in chr(10)+chr(13)+chr(9)]
print('control chars',len(bad))
