import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
L=[l.decode('utf-8') for l in b.split(b'\n')]
print('bytes',len(b),'lines',len(L),'CR',b.count(b'\r'))
for i,s in enumerate(L):
    if '剩余' in s: print('D-cand',i+1,repr(s[:120]))
for i,s in enumerate(L):
    if s.startswith('| R1621'): print('R1621-row',i+1,repr(s[:100]))
for i,s in enumerate(L):
    if s.startswith('| R1620'): print('R1620-row',i+1,repr(s[:80]))
