# -*- coding: utf-8 -*-
import io, os, shutil, time
BASE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(BASE); os.chdir(ROOT)
DOC='随机图去环数.md'
s=io.open(DOC,encoding='utf-8',newline='').read(); lines=s.split('\n')
new=io.open(os.path.join(BASE,'_blk_d227_fix.txt'),encoding='utf-8').read().rstrip('\n')
idx=[i for i,L in enumerate(lines) if L.startswith('| D-227 |')]
assert len(idx)==1, idx
old=lines[idx[0]]
lines[idx[0]]=new
ns='\n'.join(lines)
bad=[i for i,L in enumerate(lines,1) if L.count('$')%2==1]
print('lines',len(lines),'bytes',len(ns.encode('utf-8')),'usd',bad)
assert len(bad)==1
assert '\t' not in ns and '\r' not in ns
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(DOC, os.path.join(ROOT,'logs','backups','随机图去环数.md_pre_d227fix_%s.md'%ts))
io.open(DOC,'w',encoding='utf-8',newline='\n').write(ns)
print('D-227 corrected; was:',old[:80])
