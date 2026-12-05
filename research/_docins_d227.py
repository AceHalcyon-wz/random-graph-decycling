# -*- coding: utf-8 -*-
import io, os, shutil, time
BASE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(BASE); os.chdir(ROOT)
DOC='随机图去环数.md'
s=io.open(DOC,encoding='utf-8',newline='').read(); lines=s.split('\n')
row=io.open(os.path.join(BASE,'_blk_r1555_d227.txt'),encoding='utf-8').read().rstrip('\n')
idx=[i for i,L in enumerate(lines) if L.startswith('| D-226 |')]
assert len(idx)==1, idx
lines=lines[:idx[0]+1]+[row]+lines[idx[0]+1:]
new_s='\n'.join(lines)
bad=[i for i,L in enumerate(lines,1) if L.count('$')%2==1]
print('lines',len(lines),'bytes',len(new_s.encode('utf-8')),'usd_unbalanced',bad)
assert len(bad)==1
assert '\t' not in new_s and '\r' not in new_s
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(DOC, os.path.join(ROOT,'logs','backups','随机图去环数.md_pre_d227_%s.md'%ts))
io.open(DOC,'w',encoding='utf-8',newline='\n').write(new_s)
print('WROTE d227')
