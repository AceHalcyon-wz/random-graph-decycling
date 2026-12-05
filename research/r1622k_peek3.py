import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
L=[l.decode('utf-8') for l in b.split(b'\n')]
idx=[i for i,s in enumerate(L) if s.startswith('| R1621') or s.startswith('| R1620') or s.startswith('| R1619') or '见正文' in s and s.startswith('| R16')]
print(idx)
for i in idx: print(i+1, repr(L[i][:140]))
print('---- around 1990..2005')
for i in range(1988, 2006): print(i+1, repr(L[i][:120]))
