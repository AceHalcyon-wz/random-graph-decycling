import io, shutil, re

DOC = '随机图去环数.md'
shutil.copy2(DOC, 'logs/backups/decycling_2026-10-30_pre_r1946b.md')
text = io.open(DOC, 'r', encoding='utf-8', newline='').read()
anchor = '把可行证明形态进一步限定为“含跨投影混合项或跨状态二次量”。'
assert text.count(anchor) == 1, text.count(anchor)
insert = ('更强的生成元集也不够：把三个“合并投影”（把 $z$ 分别并入 $u,v,w$；合并后的图是 VC-3，$\\Delta\\succeq0$ 由 R1939-A 无条件供给）与四个投影一并作生成元并要求 $\\alpha\\ge0$，'
          '对全部四个投影同时可行的仍只有 $S=\\varnothing$ 与四个单点邻接；而 $T$-族外侧点的邻域 $S=\\{u,w,z\\}$ 使四个投影全部不可行——这正是 R1932-A 的 $\\Phi$ 单调性至今只有机检的结构原因。')
text = text.replace(anchor, anchor + insert)
lines = text.count('\n') + 1
nbytes = len(text.encode('utf-8'))
text = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：%d 行 / %d B。' % (lines, nbytes), text, count=1)
assert '\r' not in text
assert text.count('|') == 0
assert text.count('$$') % 2 == 0
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(text)
print('lines', lines, 'bytes', nbytes, 'dollars', text.count('$$'))
