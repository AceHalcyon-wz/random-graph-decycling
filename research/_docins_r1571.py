# -*- coding: utf-8 -*-
import io, json, shutil, time
P='随机图去环数.md'
pay=json.load(io.open('research/_r1571_payload.json',encoding='utf-8'))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1571_'+ts+'.md')
s=io.open(P,'r',encoding='utf-8',newline='').read(); lines=s.split('\n')
def find_idx(prefix, lines):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1, (prefix,len(hits))
    return hits[0]
A=pay['anchors']
i=find_idx(A['blocks_before'],lines); lines=lines[:i]+pay['blocks']+lines[i:]
i=find_idx(A['ledger_after'],lines); lines=lines[:i+1]+pay['ledger']+lines[i+1:]
i=find_idx(A['appB_after'],lines); lines=lines[:i+1]+pay['appB']+lines[i+1:]
i=find_idx(A['hard_after'],lines); lines=lines[:i+1]+pay['hard']+lines[i+1:]
i=find_idx(A['suffix_line'],lines); lines[i]=lines[i].rstrip()+pay['suffix']
out='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(out)
chk=io.open(P,'r',encoding='utf-8',newline='').read(); ls=chk.split('\n')
print('elems',len(ls),'bytes',len(chk.encode('utf-8')))
print('tabs',sum(1 for l in ls if '\t' in l),'CR',sum(1 for l in ls if '\r' in l))
odd=[k for k,l in enumerate(ls,1) if l.count('$')%2==1]
print('odd-$ lines',len(odd),odd[:6])
for pref in ['**R1571-A','**R1571-B','| R1571-A |','| R1571-B |','| D-249','| **H-bn**']:
    print(pref,[k for k,l in enumerate(ls,1) if l.startswith(pref)])
