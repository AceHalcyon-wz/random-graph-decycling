
# -*- coding: utf-8 -*-
import io, json, shutil, time, os
P='随机图去环数.md'
pl=json.load(io.open('research/_r1578_payload.json','r',encoding='utf-8'))
shutil.copy2(P, 'logs/backups/随机图去环数.md_pre_r1578_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
def find_idx(prefix, need=1):
    hits=[i for i,l in enumerate(L) if l.startswith(prefix)]
    assert len(hits)==need, (prefix, len(hits), [L[i][:80] for i in hits])
    return hits
# 1) blocks before review-conclusion anchor
j=find_idx(pl['block_anchor'])[0]
ins=[]
for b in pl['blocks']:
    ins.append(b); ins.append('')
L[j:j]=ins
# 2) patches: append suffix to end of anchored line (re-find after insertion)
for pt in pl['patches']:
    i=find_idx(pt['prefix'])[0]
    L[i]=L[i]+pt['suffix']
# 3) ledger rows after anchor
i=find_idx(pl['ledger_anchor'])[0]
L[i+1:i+1]=pl['ledger']
# 4) hard rows after anchor
i=find_idx(pl['hard_anchor'])[0]
L[i+1:i+1]=pl['hard']
# 5) appB rows after anchor
i=find_idx(pl['appB_anchor'])[0]
L[i+1:i+1]=pl['appB']
# 6) index replacements
cnt=0
for k,(a,b) in enumerate(pl['idx']):
    hits=[i for i,l in enumerate(L) if a in l]
    assert len(hits)==1, (a,len(hits))
    L[hits[0]]=L[hits[0]].replace(a,b); cnt+=1
out='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(out)
# validation
data=io.open(P,'r',encoding='utf-8',newline='').read()
lines=data.split('\n')
print('bytes', len(data.encode('utf-8')), 'split elems', len(lines), 'idx repl', cnt)
print('tabs', sum(1 for l in lines if chr(9) in l), 'CR', sum(1 for l in lines if chr(13) in l))
odd=[i+1 for i,l in enumerate(lines) if l.count('$')%2==1]
print('odd-$ lines count', len(odd), odd[:10])
# anchor echo
for pref in ['**R1578-A','**R1578-B','**R1578-C','**审稿结论（R1578','| R1578-A |','| R1578-B |','| R1578-C |','| **H-br** |','| D-258 |','| D-259 |','| D-260 |','| D-261 |']:
    hits=[i+1 for i,l in enumerate(lines) if l.startswith(pref)]
    print(pref, '->', hits)
