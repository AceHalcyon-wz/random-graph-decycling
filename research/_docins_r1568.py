import io, shutil, time, json
p='随机图去环数.md'
D=json.load(io.open('research/_r1568_payload.json',encoding='utf-8'))
ts=time.strftime('%Y%m%d_%H%M%S')
bak='logs/backups/随机图去环数.md_pre_r1568_'+ts+'.md'
shutil.copy2(p,bak)
s=io.open(p,'r',encoding='utf-8',newline='').read()
lines=s.split('\n')
def idx(pref, unique=True):
    hits=[i for i,L in enumerate(lines) if L.startswith(pref)]
    assert hits, 'anchor missing: '+pref
    if unique: assert len(hits)==1, 'anchor not unique: '+pref+' '+str(hits)
    return hits[0]
i=idx('**审稿结论（R1562/R1563 里程碑')
ins=[]
for b in D['blocks']: ins.extend([b,''])
lines[i:i]=ins
j=idx('| R1566-A |')
lines[j+1:j+1]=D['ledger']
k=idx('| **GAP-60**')
L=lines[k].rstrip()
assert L.endswith('|')
lines[k]=L[:-1].rstrip()+' '+D['gapAppend']+' |'
h=idx('| **H-bh** |')
lines[h+1:h+1]=D['hard']
a=idx('| D-236 |')
lines[a+1:a+1]=D['appB']
n1=0
for ii,L in enumerate(lines):
    if L.startswith('| $(L)$ 计数与塌缩 |') and 'R1531–R1555' in L:
        lines[ii]=L.replace('R1531–R1555','R1531–R1568'); n1+=1
    if L.startswith('| 补偿不等式') and 'R1190–R1563' in L:
        lines[ii]=L.replace('R1190–R1563','R1190–R1568'); n1+=1
assert n1==2, n1
out='\n'.join(lines)
io.open(p,'w',encoding='utf-8',newline='').write(out)
bad=[i+1 for i,L in enumerate(lines) if L.count('$')%2==1]
print('lines',len(lines),'bytes',len(out.encode('utf-8')))
print('backup',bak)
print('dollar_odd_count',len(bad),'first',bad[:5])
print('tabs',sum(1 for L in lines if chr(9) in L),'cr',sum(1 for L in lines if chr(13) in L))