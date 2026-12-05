
# -*- coding: utf-8 -*-
import io, shutil, time
P='随机图去环数.md'
s0=io.open(P,'r',encoding='utf-8',newline='').read()
L=s0.split(chr(10))
c=next(i for i,l in enumerate(L) if l.startswith('## 12.'))
d=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
Hs=[(i,l) for i,l in enumerate(L[c:d],start=c) if l.startswith('| **H-')]
ids=[]
for i,l in Hs:
    ids.append(l.split('|')[1].strip().strip('*'))
print('H count',len(Hs))
print('first',ids[0],'last',ids[-1])
i_u=next(k for k,(i,l) in enumerate(Hs) if 'H-u' in l)
i_bqs=next(k for k,(i,l) in enumerate(Hs) if 'H-bq' in l)
print('i_u',i_u,'i_bq',i_bqs,'block len',i_bqs-i_u)
old=sum(len(Hs[k][1].encode('utf-8')) for k in range(i_u,i_bqs))
print('block bytes',old)
BK='logs/backups/随机图去环数.md_pre_tidy8_%s.md'%time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P,BK)
row="| **H-u…H-bp** | $\\Delta$ 侧逐轮硬伤（R1500–R1574，$m=2n-4$ 恒等式与相邻对 Kahn 路线）：GAP-60 未被局部构造闭合——单边翻转完美匹配 $102/240$ 失败、$15.2\\%$ 的 $(S,I)$ 染色无好边、$12$ 条规范选边规则失效、逐分支配对/单边注入/单边匹配/度数平衡 $k$ 步/$\\sigma$-恒等式族/线性证书（唯一性 no-go）/加权 $\\Delta$ 全部判死；$\\Delta\\equiv0$ 只在 $n\\le8$ 由形状定理闭合 | 逐条见 §9.4 同名 R 条目；不得把上述任一格式当作 GAP-60 的证明路线 |"
a=Hs[i_u][0]; b=Hs[i_bqs][0]
L=L[:a]+[row]+L[b:]
s='\n'.join(L)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('POST bytes',len(s.encode('utf-8')),'split',len(L))
print('odd',[i+1 for i,l in enumerate(L) if l.count('$')%2==1])
print('tabs',sum(1 for l in L if chr(9) in l),'CR',sum(1 for l in L if chr(13) in l))
