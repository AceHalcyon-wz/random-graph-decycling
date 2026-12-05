import io, json, os, shutil, time
DOC='随机图去环数.md'
p=json.load(io.open('research/_r1569_payload.json',encoding='utf-8'))
ts=time.strftime('%Y%m%d_%H%M%S')
os.makedirs('logs/backups',exist_ok=True)
bak='logs/backups/随机图去环数.md_pre_r1569_%s.md'%ts
shutil.copy2(DOC,bak)
print('backup',bak)
raw=io.open(DOC,encoding='utf-8',newline='').read()
lines=raw.split('\n')
print('before lines',len(lines),'bytes',len(raw.encode('utf-8')))

def find_idx(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1,'anchor fail %r %r'%(prefix,hits)
    return hits[0]

i=find_idx('**审稿结论（R1562/R1563 里程碑，增量）**')
ins=[]
for b in p['blocks']:
    ins.append(b); ins.append('')
lines[i:i]=ins

i=find_idx('**（R1518-C 增量）**')
lines[i+1:i+1]=[p['gapinc']]

i=find_idx('| R1568-D |')
lines[i+1:i+1]=p['ledger']

i=find_idx('| **H-bi** |')
lines[i+1:i+1]=p['hard']

i=find_idx('| D-240 |')
lines[i+1:i+1]=p['appB']

out='\n'.join(lines)
io.open(DOC,'w',encoding='utf-8',newline='').write(out)
print('after lines',len(lines),'bytes',len(out.encode('utf-8')))
# verify
chk=io.open(DOC,encoding='utf-8',newline='').read().split('\n')
print('tabs',sum(1 for l in chk if chr(9) in l),'CR',sum(1 for l in chk if chr(13) in l))
odd=[k+1 for k,l in enumerate(chk) if l.count('$')%2==1]
print('odd-dollar lines',odd)
print('R1569 blocks',sum(1 for l in chk if l.startswith('**R1569-')),'ledger',sum(1 for l in chk if l.startswith('| R1569-')),'hard',sum(1 for l in chk if l.startswith('| **H-bj') or l.startswith('| **H-bk')),'appB',sum(1 for l in chk if l.startswith('| D-24')))