import io, json, os, shutil, time
DOC='随机图去环数.md'
p=json.load(io.open('research/_r1569f_payload.json',encoding='utf-8'))
ts=time.strftime('%Y%m%d_%H%M%S')
bak='logs/backups/随机图去环数.md_pre_r1569f_%s.md'%ts
shutil.copy2(DOC,bak)
print('backup',bak)
raw=io.open(DOC,encoding='utf-8',newline='').read()
lines=raw.split('\n')
print('before',len(lines),len(raw.encode('utf-8')))
def find_idx(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1,'anchor %r %r'%(prefix,hits)
    return hits[0]
i=find_idx('**审稿结论（R1569 里程碑）**')
lines[i:i]=[p['blocks'][0],'']
i=find_idx('**审稿结论（R1569 里程碑）**')
lines[i]=lines[i]+p['review_suffix']
i=find_idx('| R1569-E |')
lines[i+1:i+1]=p['ledger']
i=find_idx('| D-244 |')
lines[i+1:i+1]=p['appB']
out='\n'.join(lines)
io.open(DOC,'w',encoding='utf-8',newline='').write(out)
chk=io.open(DOC,encoding='utf-8',newline='').read().split('\n')
print('after',len(chk),len('\n'.join(chk).encode('utf-8')))
print('tabs',sum(1 for l in chk if chr(9) in l),'CR',sum(1 for l in chk if chr(13) in l))
print('odd',[k+1 for k,l in enumerate(chk) if l.count('$')%2==1])
print('blocks',sum(1 for l in chk if l.startswith('**R1569-F')),'ledger',sum(1 for l in chk if l.startswith('| R1569-F')),'D245',sum(1 for l in chk if l.startswith('| D-245 |')),'suffix',sum(1 for l in chk if 'R1569-F' in l))