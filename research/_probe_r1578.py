
import io
p='随机图去环数.md'
L=io.open(p,'r',encoding='utf-8',newline='').read().split('\n')
print('total split elems', len(L))
import re
for i,l in enumerate(L):
    if l.startswith('**R1576') or l.startswith('**审稿结论（R1576') or l.startswith('| **GAP-60**') or l.startswith('| R1576') or l.startswith('| **H-bq**') or l.startswith('| D-25'):
        print(i+1, l[:200])
print('---- search 1768 / 75/5000 / 6435 ----')
for i,l in enumerate(L):
    for pat in ['1768','75/5000','max4','2n-m\\ne 4','2n−m≠4','≠4']:
        if pat in l:
            print(i+1, 'PAT',pat,':',l[:300]); break
print('---- A.5 index lines ----')
for i,l in enumerate(L):
    if 'R1531' in l and ('R1576' in l or 'R1575' in l):
        print(i+1, l[:250])
