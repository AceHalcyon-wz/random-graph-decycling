
# -*- coding: utf-8 -*-
import io, time, shutil
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
shutil.copy2(P,'logs/backups/随机图去环数.md_pre_tidy9_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
L=s.split(chr(10))
# 1) title
i=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
assert L[i].strip()=='## 附录 A 关键 R 台账与分区索引'
L[i]='## 附录 A 关键 R 台账'
# 2) drop deletion note line (nav)
j=next(i for i,l in enumerate(L) if l.startswith('旧 A.5 分区索引已删除'))
del L[j]
# 3) governance row replace
k=next(i for i,l in enumerate(L) if l.startswith('| 2026-10-23 压缩整理（第二轮'))
L[k]='@@GOV@@'
s2=chr(10).join(L)
B=len(s2.encode('utf-8'))-len('@@GOV@@')
# compute final bytes after substitution: build row approximately then measure
tmpl=("| 2026-10-23 压缩整理（第二轮，全量载入优化） | 519940 B / 2307 行 -> **%d B / %d 行** (%.1f%% 减少)，"
"R 条目零删除（仅删 A.5 导航索引、并把 §12.3 的 47 行逐轮硬伤并为范围行；被并入的 R-id 仍由 §9.4 / §10.2 同名条目承载），"
"数值与公式逐字未改：① §9.4 的 15 段逐里程碑审稿结论 -> 一张压缩表（里程碑｜增量｜缺口）、GAP-60 逐轮登记段 -> 单段摘要（$-18.0$ KB）；"
"② 其余 10 段审稿结论 -> 一句式密度行（$-6.9$ KB）；③ 删除 A.5 分区索引；§11 工程节 $5437\\to1581$ B；附录 F 计算矩阵改紧凑三列 $4679\\to3300$ B；"
"④ 附录 A 台账 129 行结论改「见正文」（正文为唯一权威，$-23.9$ KB）；⑤ §12.3 的 H-u…H-bp 共 47 行并为一行范围行（$-15.1$ KB）。"
"同轮改写 AGENT.md §6.4（判据 = 单位数学信息量字节数最小；禁导航 / 轮次 / 重复叙述；压缩口径与 D-196 / raw-string / harness 写盘纪律）。 |")
# iterate to fixpoint for byte count
row=tmpl%(B+2,len(L),100*(519940-B)/519940)
B2=B+len(row.encode('utf-8'))-5*0
# recompute with actual final
for _ in range(3):
    s3=s2.replace('@@GOV@@',row)
    Lf=s3.split(chr(10)); bf=len(s3.encode('utf-8'))
    row=tmpl%(bf,len(Lf),100*(519940-bf)/519940)
s3=s2.replace('@@GOV@@',row)
io.open(P,'w',encoding='utf-8',newline='').write(s3)
Lf=s3.split(chr(10))
print('final bytes',len(s3.encode('utf-8')),'lines',len(Lf))
print('odd',[i+1 for i,l in enumerate(Lf) if l.count('$')%2==1])
print('tabs',sum(1 for l in Lf if chr(9) in l),'CR',sum(1 for l in Lf if chr(13) in l))
print('A.5 left',s3.count('A.5'),'分区索引 left',s3.count('分区索引'))
