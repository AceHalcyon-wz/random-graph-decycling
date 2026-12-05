
# -*- coding: utf-8 -*-
import io, difflib, glob
new='随机图去环数.md'
old=sorted(glob.glob('logs/backups/随机图去环数.md_pre_r1574_*.md'))[-1]
print('old',old)
A=io.open(old,'r',encoding='utf-8',newline='').read().split('\n')
B=io.open(new,'r',encoding='utf-8',newline='').read().split('\n')
print('old lines',len(A),'new lines',len(B))
sm=difflib.SequenceMatcher(None,A,B,autojunk=False)
ops=[o for o in sm.get_opcodes() if o[0]!='equal']
print('nops',len(ops))
for tag,i1,i2,j1,j2 in ops:
    print(tag,i1,i2,j1,j2, 'removed',i2-i1,'added',j2-j1)
