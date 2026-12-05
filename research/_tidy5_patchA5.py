
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
BK='logs/backups/随机图去环数.md_pre_tidy5_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,BK)
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split('\n')
# 1) drop A.5 navigation
i0=next(i for i,l in enumerate(L) if l.startswith('### A.5 分区索引'))
i1=i0
while i1+1<len(L) and not L[i1+1].startswith('---'):
    i1+=1
old_lines=L[i0:i1+1]
repl=['旧 A.5 分区索引已删除（全量载入上下文时无导航价值）：R 编号按路线见 A.1–A.4 各表；表中未列的编号，其原文见 §A 首行所引的全量存档。','']
L2=L[:i0]+repl+L[i1+1:]
# 2) fix note line referencing A.5
n=next(i for i,l in enumerate(L2) if l.startswith('> 本表只列'))
assert '§A.5 分区索引' in L2[n]
L2[n]=L2[n].replace('其余编号的分布见 §A.5 分区索引，逐条原文与历史措辞存','其余编号的原文与历史措辞存')
s2='\n'.join(L2)
io.open(P,'w',encoding='utf-8',newline='').write(s2)
print('backup',BK,'removed lines',len(old_lines),'bytes',len(s.encode('utf-8')),'->',len(s2.encode('utf-8')))
