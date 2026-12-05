
# -*- coding: utf-8 -*-
import io, shutil, time
BT = chr(96)
P = 'AGENT.md'
shutil.copy2(P, 'logs/backups/AGENT.md_pre_numfix_%s.md' % time.strftime('%Y%m%d_%H%M%S'))
s = io.open(P, 'r', encoding='utf-8', newline='').read()

edits = []
# 1) §6.4 基准字节数
old1 = '**基准**：2026-10-23 压缩后 2191 行 / 449618 B（压缩前 2307 行 / 519940 B）。'
new1 = '**基准**：2026-10-23 压缩后 2191 行 / 450429 B（压缩前 2307 行 / 519940 B）。'
edits.append((old1, new1))
# 2) 纪律 7 陈旧政策句
old2 = '文档**不设行数/字节上限**（2026-09-15 用户指令解除），但**简洁为硬要求**'
new2 = '文档**不设行数/字节上限**（2026-09-15 用户指令解除），但自 2026-10-23 起**判据 = 全量载入下单位数学信息量的字节数最小**（见 §6.4），且**简洁为硬要求**'
edits.append((old2, new2))
# 3) 开工清单四份体量
old3 = '四份合计约 0.40 MB（2026-10-17 合并后实测 417,546 B；'
new3 = ('四份合计约 0.59 MB（2026-10-23 压缩后实测 620,559 B：' + BT + '随机图去环数.md' + BT + ' 450,429、'
        + BT + 'research/README.md' + BT + ' 114,681、' + BT + 'AGENT.md' + BT + ' 44,380、' + BT + 'README.md' + BT + ' 11,069；')
edits.append((old3, new3))

for old, new in edits:
    c = s.count(old)
    assert c == 1, (c, old[:60])
    s = s.replace(old, new)

io.open(P, 'w', encoding='utf-8', newline='').write(s)
print('bytes', len(s.encode('utf-8')), 'lines', len(s.split(chr(10))))
print('tabs', s.count(chr(9)), 'CR', s.count(chr(13)))
# 校验
for old, new in edits:
    assert new in s
print('OK all 3 edits applied')
# 残留检查
for pat in ['449618','0.40 MB','2026-09-15 用户指令解除），但**简洁']:
    print('leftover', pat, s.count(pat))
