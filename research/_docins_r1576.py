
# -*- coding: utf-8 -*-
import io, json, shutil, time
P='随机图去环数.md'
pay=json.load(io.open('research/_r1576_payload.json','r',encoding='utf-8'))
ts=time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_r1576_%s.md'%ts)
txt=io.open(P,'r',encoding='utf-8',newline='').read()
lines=txt.split('\n')
def find_first(prefix):
    idx=[i for i,l in enumerate(lines) if l.startswith(prefix)]
    assert len(idx)==1, (prefix, idx)
    return idx[0]
# 1 blocks
j=find_first(pay['anchors']['blocksPrefix'])
block_txt='\n'.join(pay['blocks'])
lines[j:j]=[block_txt,'']
# 2 gap append
k=find_first(pay['anchors']['gapPrefix'])
assert not lines[k].rstrip().endswith('|'), 'gap row ends with pipe'
lines[k]=lines[k].rstrip()+pay['gap']
# 3 ledger
k=find_first(pay['anchors']['ledgerAfter'])
lines[k+1:k+1]=pay['ledger']
# 4 hard
k=find_first(pay['anchors']['hardAfter'])
lines[k+1:k+1]=[pay['hard']]
# 5 appB
k=find_first(pay['anchors']['appBAfter'])
lines[k+1:k+1]=pay['appB']
# 6 index replacements
cnt=0
for i,l in enumerate(lines):
    nl=l.replace('R1531\u2013R1574','R1531\u2013R1576').replace('R1190\u2013R1574','R1190\u2013R1576')
    if nl!=l:
        lines[i]=nl; cnt+=1
print('idx lines changed',cnt)
out='\n'.join(lines)
io.open(P,'w',encoding='utf-8',newline='').write(out)
# checks
lines2=out.split('\n')
print('elems',len(lines2),'bytes',len(out.encode('utf-8')))
print('tabs',sum(1 for l in lines2 if chr(9) in l),'CR',sum(1 for l in lines2 if chr(13) in l))
odd=[i+1 for i,l in enumerate(lines2) if l.count('$$')%2==1 or (l.count('$')-2*l.count('$$'))%2==1]
print('odd-dollar lines',odd[:10],'count',len(odd))
print('R1576 blocks present:',sum(1 for l in lines2 if l.startswith('**R1576-')))
print('ledger rows:',sum(1 for l in lines2 if l.startswith('| R1576-')))
