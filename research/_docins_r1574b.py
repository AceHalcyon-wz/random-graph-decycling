
# -*- coding: utf-8 -*-
import io, json, shutil, datetime, glob
DOC='随机图去环数.md'
# restore from backup (pre-insert)
old=sorted(glob.glob('logs/backups/随机图去环数.md_pre_r1574_*.md'))[-1]
shutil.copy2(old,DOC)
payload=json.load(io.open('research/_r1574_payload.json',encoding='utf-8'))
ts=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
bak='logs/backups/随机图去环数.md_pre_r1574b_%s.md'%ts
shutil.copy2(DOC,bak)
lines=io.open(DOC,'r',encoding='utf-8',newline='').read().split('\n')
def find_idx(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1, (prefix,hits)
    return hits[0]
i=find_idx('**审稿结论（R1573 里程碑）**')
ins=[]
for b in payload['blocks']:
    ins.append(b); ins.append('')
lines[i:i]=ins
j=find_idx('| **GAP-60**')
row=lines[j]
if row.rstrip().endswith('|'):
    lines[j]=row.rstrip()[:-1]+payload['gap']+' |'
else:
    lines[j]=row.rstrip()+payload['gap']
j=find_idx('| R1573-C |')
lines[j+1:j+1]=list(payload['ledger'])
j=find_idx('| **H-bo** |')
lines[j+1:j+1]=[payload['hard']]
j=find_idx('| D-252 |')
lines[j+1:j+1]=list(payload['appB'])
for a,b in payload['idx']:
    hits=[k for k,l in enumerate(lines) if a in l]
    assert len(hits)==1, (a,hits)
    lines[k]=lines[k].replace(a,b)
io.open(DOC,'w',encoding='utf-8',newline='').write('\n'.join(lines))
txt=io.open(DOC,'r',encoding='utf-8',newline='').read()
print('elems',len(lines),'bytes',len(txt.encode('utf-8')))
print('tabs',txt.count('\t'),'CR',txt.count('\r'))
odd=[n+1 for n,l in enumerate(txt.split('\n')) if l.count('$')%2]
print('odd',odd)
for pref in ['**R1574-A','**R1574-B','**R1574-C','**审稿结论（R1574','| R1574-A |','| R1574-B |','| R1574-C |','| **H-bp** |','| D-253 |','| D-254 |','| $(L)$ 计数与塌缩 |','| 补偿不等式（含 $\\Delta$ 侧） |']:
    print(pref, find_idx(pref))
print('bak',bak)
