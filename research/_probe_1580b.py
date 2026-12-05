
import io
p='随机图去环数.md'
s=io.open(p,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
for i,l in enumerate(L):
    if '审稿结论' in l and i<1500:
        print('rev line',i+1,':',l[:120])
print('---- A.5 index lines with R1531/R1190:')
for i,l in enumerate(L):
    if ('R1531' in l or 'R1190' in l) and i>1800:
        print(' idx line',i+1,':',l[:160])
print('---- 9.4 region end (lines 1335-1380):')
for i in range(1334,1380):
    print(' ',i+1,':',L[i][:100])
