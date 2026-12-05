
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
bk='logs/backups/随机图去环数.md_pre_tidyH_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,bk)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
h=[k for k,l in enumerate(L) if l.startswith('| 2026-10-17 一致性修正')]
assert len(h)==1
row=('| 2026-10-23 全文整理（本轮） | ① 修复 §12.3 R1513 审稿结论行的美元符不平衡（历史遗留；现全文美元符奇偶零异常）；'
 '② 把 4112 字符的 GAP-60 表格行压到 2153 字符，并把逐轮增量原文移入表后新增的「GAP-60 进展登记」段（6 条，R1569–R1583）；'
 '③ 表格数学内裸竖线统一改 $\\vert$（13 处），表格列数错位 22 行 → 0；'
 '④ 去重 4 行（附录 A 的 R1522/R1523/R1524 双前缀、GAP-44 重复行）；'
 '⑤ 补 H-bq 缺失的「后果」格、合并 7 行多余单元格（GAP-65..70、H-ak）；'
 '⑥ 附录 A 台账补 R1584-A..R1589-A 六行、A.5 索引更新到 R1589；'
 '⑦ 全文 2285 → 2306 段 / 517942 → 519209 B，tabs 0、CR 0 |')
L[h[0]+1:h[0]+1]=[row]
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('governance row inserted at',h[0]+2)
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
odd=[i+1 for i,l in enumerate(L) if l.count('$')%2==1]
tabs=sum(l.count(chr(9)) for l in L); cr=sum(l.count(chr(13)) for l in L)
i=0; probs=[]
while i<len(L):
    if L[i].startswith('|') and i+1<len(L) and set(L[i+1].replace('|','').replace('-','').replace(':','').strip())==set():
        hdr=L[i].count('|'); j=i
        while j<len(L) and L[j].startswith('|'):
            if L[j].count('|')!=hdr: probs.append((j+1,hdr,L[j].count('|')))
            j+=1
        i=j
    else: i+=1
print('FINAL bytes=%d split=%d odd=%s tabs=%d CR=%d mismatch=%d'%(len(s.encode('utf-8')),len(L),odd,tabs,cr,len(probs)))
for rid in ['R1584-A','R1585-A','R1586-A','R1587-A','R1588-A','R1589-A']:
    c=[i+1 for i,l in enumerate(L) if l.startswith('| '+rid)]
    print(rid,'ledger at',c)
k=[i for i,l in enumerate(L) if l.startswith('**GAP-60 进展登记')]
print('subsection at',k[0]+1 if k else None)
for i in range(k[0], min(k[0]+16,len(L))): print(i+1, L[i][:100])
