import io, json, shutil, time
DOC='随机图去环数.md'
p=json.load(io.open('research/_r1569h_payload.json',encoding='utf-8'))
bak='logs/backups/随机图去环数.md_pre_r1569h_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(DOC,bak); print('backup',bak)
raw=io.open(DOC,encoding='utf-8',newline='').read()
lines=raw.split('\n'); print('before',len(lines),len(raw.encode('utf-8')))
def find_idx(prefix):
    hits=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits)==1,'anchor %r %r'%(prefix,hits)
    return hits[0]
i=find_idx('**审稿结论（R1569 里程碑）**')
lines[i:i]=[p['blocks'][0],'']
i=find_idx('**审稿结论（R1569 里程碑）**')
lines[i]=lines[i]+p['review_suffix']
i=find_idx('| R1569-G |')
lines[i+1:i+1]=p['ledger']
i=find_idx('| **GAP-60**')
lines[i]=lines[i]+p['gap_append']
n1=sum(1 for l in lines if 'R1531–R1568' in l); n2=sum(1 for l in lines if 'R1190–R1568' in l)
print('index hits',n1,n2)
lines=[l.replace('R1531–R1568','R1531–R1569').replace('R1190–R1568','R1190–R1569') for l in lines]
out='\n'.join(lines)
io.open(DOC,'w',encoding='utf-8',newline='').write(out)
chk=io.open(DOC,encoding='utf-8',newline='').read().split('\n')
print('elems',len(chk),'bytes',len('\n'.join(chk).encode('utf-8')))
print('tabs',sum(1 for l in chk if chr(9) in l),'CR',sum(1 for l in chk if chr(13) in l))
print('odd',[k+1 for k,l in enumerate(chk) if l.count('$')%2==1])
print('H',sum(1 for l in chk if l.startswith('**R1569-H')),'led',sum(1 for l in chk if l.startswith('| R1569-H')),'idx',sum(1 for l in chk if 'R1531–R1569' in l)+sum(1 for l in chk if 'R1190–R1569' in l))