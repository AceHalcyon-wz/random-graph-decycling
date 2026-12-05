
# -*- coding: utf-8 -*-
import io, re, shutil, time
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
# locate review-conclusion region
i0=next(i for i,l in enumerate(L) if l.startswith('**审稿结论（R1582 里程碑）'))
i1=next(i for i,l in enumerate(L) if l.startswith('**审稿结论（R1502 里程碑'))
print('region',i0+1,i1+1)
# collect R-ids inside region
ids=set(re.findall(r'R(\d{4})', '\n'.join(L[i0:i1+1])))
outside=set(re.findall(r'R(\d{4})', '\n'.join(L[:i0]+L[i1+1:])))
print('ids in region',len(ids),'missing outside:',sorted(ids-outside))
# also stats of region size
print('region bytes',len('\n'.join(L[i0:i1+1]).encode('utf-8')))
# GAP-60 progress subsection bounds
j0=next(i for i,l in enumerate(L) if l.startswith('**GAP-60 进展登记'))
j1=j0
while j1+1<len(L) and not L[j1+1].startswith('---'):
    j1+=1
print('gap-sub',j0+1,j1+1,'bytes',len('\n'.join(L[j0:j1+1]).encode('utf-8')))
