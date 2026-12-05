
# -*- coding: utf-8 -*-
import io, shutil, time
BT=chr(96)
P='AGENT.md'
shutil.copy2(P,'logs/backups/AGENT.md_pre_selfnum_%s.md'%time.strftime('%Y%m%d_%H%M%S'))
s=io.open(P,'r',encoding='utf-8',newline='').read()
old='四份合计约 0.59 MB（2026-10-23 压缩后实测 620,559 B：'+BT+'随机图去环数.md'+BT+' 450,429、'+BT+'research/README.md'+BT+' 114,681、'+BT+'AGENT.md'+BT+' 44,380、'+BT+'README.md'+BT+' 11,069；'
new='四份合计约 0.59 MB（2026-10-23 压缩后实测 620,771 B：'+BT+'随机图去环数.md'+BT+' 450,429、'+BT+'research/README.md'+BT+' 114,681、'+BT+'AGENT.md'+BT+' 44,592、'+BT+'README.md'+BT+' 11,069；'
assert s.count(old)==1
s=s.replace(old,new)
io.open(P,'w',encoding='utf-8',newline='').write(s)
print('bytes',len(s.encode('utf-8')),'lines',len(s.split(chr(10))),'tabs',s.count(chr(9)),'CR',s.count(chr(13)))
print('selfnum ok', '620,771 B' in s, '44,592' in s)
