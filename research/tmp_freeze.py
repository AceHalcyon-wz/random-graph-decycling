
import hashlib,sys,subprocess,re
p='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(p,'rb').read()
print('bytes',len(raw))
print('sha256',hashlib.sha256(raw).hexdigest())
print('LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'tabs',raw.count(b'\t'))
print('dollars',raw.count(b'$'),'even',raw.count(b'$')%2==0)
print('at_signs',raw.count(b'@'),'double_at',raw.count(b'@@'))
t=re.findall(rb'^\*\*(R\d+)\xeF\xbc\x88',raw,re.M)
ids=[x.decode() for x in t]
print('titles',len(ids),'unique',len(set(ids)),'max',max(ids,key=lambda s:int(s[1:])))
lines=raw.split(b'\n')
def f(pre):
    q=pre.encode('utf-8'); return [i+1 for i,l in enumerate(lines) if l.startswith(q)]
print('R1701 body',f('**R1701（'),'ledger',f('| R1701 | (A4'),'appendix',f('| R1701 | 见正文'))
