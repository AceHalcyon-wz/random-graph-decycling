
# -*- coding: utf-8 -*-
import io, re, collections
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
# (a) odd-$ line detail
l=L[1388]
pos=[i for i,ch in enumerate(l) if ch=='$']
print('line1389 len',len(l),'dollar positions',len(pos))
print('tail:',repr(l[-200:]))
print('full head:',repr(l[:300]))
# (b) ledger coverage
allR=set(re.findall(r'R(\d{4})-([A-Za-z]{1,2})', '\n'.join(L)))
textR=set('R%s-%s'%t for t in allR)
ledger=[x for x in L if x.startswith('| R') and x.count('|')>=4]
ledR=set()
for x in ledger:
    mm=re.match(r'\|\s*(R\d{4}-[A-Za-z]{1,2})\s*\|', x)
    if mm: ledR.add(mm.group(1))
print('R ids in doc:',len(textR),'ledger rows:',len(ledger),'ledger ids:',len(ledR))
missing=sorted(textR-ledR)
print('missing in ledger:',len(missing))
print(missing[:60])
# (c) duplicated prefix rows
dup=[(i+1,L[i][:70]) for i in range(len(L)) if re.match(r'\| R\d{4}(-[A-Za-z]{1,2})? \|\|', L[i])]
print('duplicated-prefix rows:',len(dup))
for d in dup[:10]: print(d)
