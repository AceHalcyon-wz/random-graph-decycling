# -*- coding: utf-8 -*-
import sys, re, collections
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
print('bytes',len(raw),'lines',len(lines),'CR',raw.count(b'\r'),'LF',raw.count(b'\n'))
txt=raw.decode('utf-8')
print('R1662 count',txt.count('R1662'),'@@@',txt.count('@@@'))
# titles
tit=[(i+1,m.group(1)) for i,l in enumerate(lines) for m in [re.match(r'^\*\*(R\d+)（',l.decode('utf-8'))] if m]
print('titles',len(tit),'last5',tit[-5:])
c=collections.Counter(t for _,t in tit)
print('dups',[k for k,v in c.items() if v>1])
# body line 1158
print('L1158',lines[1157].decode('utf-8')[:120])
print('L1159',lines[1158].decode('utf-8')[:120])
print('L1570 ledger R1661 present:', lines[1570].decode('utf-8').startswith('| R1661 | (A4'))
print('L1571 ledger R1662:', lines[1571].decode('utf-8')[:80], 'pipes', lines[1571].decode('utf-8').count('|'))
print('L2120 app R1662:', lines[2120].decode('utf-8')[:80], 'pipes', lines[2120].decode('utf-8').count('|'))
print('L1063 tail:', lines[1062].decode('utf-8')[-160:])
# control chars
bad=[(i+1,repr(ch)) for i,l in enumerate(lines) for ch in l.decode('utf-8') if ord(ch)<32 and ch not in '\t']
print('ctrl chars',bad[:5],len(bad))
# dollars parity per line in new body
b=lines[1157].decode('utf-8')
print('body dollars even:', b.count('$')%2==0, 'len',len(b))
