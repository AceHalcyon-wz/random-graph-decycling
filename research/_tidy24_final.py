
# -*- coding: utf-8 -*-
import io, time
P='AGENT.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
bad='（如 '+chr(96)*2+' 编号占位）'
good='（如 PBT 六字符标记）'
assert s.count(bad)==1
s=s.replace(bad,good)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('ok bytes',len(s.encode('utf-8')))
# append governance row to doc appendix H
Q='随机图去环数.md'
t=io.open(Q,'r',encoding='utf-8',newline='').read()
L=t.split(chr(10))
c=next(i for i,l in enumerate(L) if l.startswith('## 附录 H'))
# find last table row in appendix H (file end region)
last=None
for i in range(c,len(L)):
    if L[i].startswith('| 2026-10-23 全文整理'): last=i
row="| 2026-10-23 压缩整理（第二轮，全量载入优化） | 519940 B / 2307 行 → **449618 B / 2191 行**（$-13.5\\%$），R 编号零丢失、数值与公式逐字未改：① §9.4 的 15 段逐里程碑审稿结论压缩为一张表（里程碑｜增量｜缺口），GAP-60 逐轮登记段压成单段摘要（$-18.0$ KB）；② 其余 10 段审稿结论各压为一句式密度行（$-6.9$ KB）；③ 删除 A.5 分区索引（导航类）与 §11 工程节（$5437\\to1581$ B）、附录 F 计算矩阵改为紧凑三列表（$4679\\to3300$ B）；④ 附录 A 台账 129 行结论改为「见正文」（正文同名条目为唯一权威，$-23.9$ KB）；⑤ §12.3 硬伤表的 H-u…H-bp 共 47 行合并为一行范围行（$-15.1$ KB）。同轮改写 AGENT.md §6.4：体量判据改为「单位数学信息量字节数最小」＋禁导航/轮次/重复叙述＋压缩口径与 D-196/raw-string/harness 写盘纪律。 |"
L=L[:last+1]+[row]+L[last+1:]
s2=chr(10).join(L)
io.open(Q,'w',encoding='utf-8',newline='').write(s2)
print('doc bytes',len(s2.encode('utf-8')),'split',len(L))
print('odd',[i+1 for i,l in enumerate(L) if l.count('$')%2==1])
print('tabs',sum(1 for l in L if chr(9) in l),'CR',sum(1 for l in L if chr(13) in l))
