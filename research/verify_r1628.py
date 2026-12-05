# verify_r1628.py
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
print('bytes',len(raw),'lines',len(L),'CR',raw.count(b'\r'))
txt=[l.decode('utf-8') for l in L]
hits=[(i+1,l) for i,l in enumerate(txt) if l.startswith('**R1628（')]
print('body hits',[(i,len(l)) for i,l in hits])
for i,l in hits: print('  body head:',l[:160]); print('  body tail:',l[-160:])
led=[(i+1,len(l)) for i,l in enumerate(txt) if l.startswith('| R1628 | (A4)')]
app=[(i+1,len(l)) for i,l in enumerate(txt) if l.startswith('| R1628 | 见正文')]
print('ledger',led,'appendix',app)
print('pipes',[txt[i-1].count('|') for i,_ in led],[txt[i-1].count('|') for i,_ in app])
print('R1628 occurrences',raw.count('R1628'.encode()))
print('@@ residue',raw.count(b'@@'),'placeholder @ residue',len(re.findall(rb'@[A-Z0-9_]{3,}@',raw)))
ids=re.findall(r'^\*\*(R\d+)（',"\n".join(txt),flags=re.M)
print('body R ids',len(ids),'unique',len(set(ids)),'max',max(int(x[1:]) for x in ids))
print('hardstep line len',len(txt[1062]))
print('hardstep tail:',txt[1062][-300:])
