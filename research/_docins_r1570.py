# -*- coding: utf-8 -*-
import io, json, shutil, time
P='随机图去环数.md'
pay=json.load(io.open('research/_r1570_payload.json',encoding='utf-8'))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1570_'+ts+'.md')
s=io.open(P,'r',encoding='utf-8',newline='').read()
lines=s.split('\n')
def find_idx(prefix, lines):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1, (prefix, len(hits))
    return hits[0]
A=pay['anchors']
i=find_idx(A['blocks_before'],lines); lines=lines[:i]+pay['blocks']+lines[i:]
i=find_idx(A['ledger_after'],lines);  lines=lines[:i+1]+pay['ledger']+lines[i+1:]
i=find_idx(A['appB_after'],lines);    lines=lines[:i+1]+pay['appB']+lines[i+1:]
i=find_idx(A['hard_after'],lines);    lines=lines[:i+1]+pay['hard']+lines[i+1:]
i=find_idx(A['gap_prefix'],lines); row=lines[i]
if row.rstrip().endswith('|'):
    j=row.rstrip().rfind('|'); lines[i]=row[:j]+pay['gap']+' |'
else:
    lines[i]=row.rstrip()+pay['gap']
out='\n'.join(lines)
for a,b in pay['idx_repl']:
    c=out.count(a); print('idx repl',a,'->',b,'count',c); out=out.replace(a,b)
io.open(P,'w',encoding='utf-8',newline='').write(out)
chk=io.open(P,'r',encoding='utf-8',newline='').read(); ls=chk.split('\n')
print('elems',len(ls),'bytes',len(chk.encode('utf-8')))
print('tabs',sum(1 for l in ls if '\t' in l),'CR',sum(1 for l in ls if '\r' in l))
odd=[k for k,l in enumerate(ls,1) if l.count('$')%2==1]
print('odd-$ lines',len(odd),odd[:10])
import re
for pref in ['**R1570-A','**R1570-B','**R1570-C','**审稿结论（R1570','| R1570-A |','| R1570-B |','| R1570-C |','| D-246','| **H-bm**']:
    print(pref, [k for k,l in enumerate(ls,1) if l.startswith(pref)])
