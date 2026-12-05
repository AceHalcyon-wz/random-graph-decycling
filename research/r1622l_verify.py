import sys, re
sys.stdout.reconfigure(encoding='utf-8')
b=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
L=[l.decode('utf-8') for l in b.split(b'\n')]
print('bytes',len(b),'lines',len(L),'CR',b.count(b'\r'))
for i in (1117,1118,1119):
    print('---',i+1,'len',len(L[i])); print(L[i][:180],'...',L[i][-160:])
for i in (1489,1490,1491):
    print('---',i+1,'pipes',L[i].count('|'),'len',len(L[i])); print(L[i][:140],'...',L[i][-130:])
for i in (1998,1999,2000):
    print('---',i+1,'len',len(L[i])); print(L[i][:160])
print('--- 1063 tail:', L[1062][-330:])
ids=[m.group(1) for s in L for m in [re.match(r'\*\*(R\d{4})（',s)] if m]
print('body R-ids:', len(ids), 'unique', len(set(ids)), 'last6', ids[-6:])
print('R1622 occurrences:', b.decode('utf-8',errors='replace').count('R1622'))
print('append ends line 1063 len', len(L[1062]))
