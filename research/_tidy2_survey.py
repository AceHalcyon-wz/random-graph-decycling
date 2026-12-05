
# -*- coding: utf-8 -*-
import io, re, collections
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
print('bytes',len(s.encode('utf-8')),'lines',len(L))
# section sizes
heads=[(i,l) for i,l in enumerate(L) if l.startswith('## ')]
for k,(i,l) in enumerate(heads):
    end=heads[k+1][0] if k+1<len(heads) else len(L)
    b=len('\n'.join(L[i:end]).encode('utf-8'))
    print('%6d B %5d lines  %s'%(b,end-i,l[:60]))
# paragraph length distribution (non-table lines)
paras=[(len(l),i+1) for i,l in enumerate(L) if not l.startswith('|') and len(l)>300]
paras.sort(reverse=True)
print('top long paragraphs:',len(paras))
for p in paras[:10]: print(p)
# review-conclusion count and total bytes
idx=[i for i,l in enumerate(L) if l.startswith('**审稿结论')]
print('review conclusions:',len(idx))
