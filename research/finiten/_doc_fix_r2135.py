import io, re
P = '随机图去环数.md'
t = io.open(P, encoding='utf-8', newline='').read()
B0 = len(t.encode('utf-8')); L0 = t.count('\n') + 1
a = '合计 $90$ 个三元组'
b = '合计 $128$ 个三元组（其中 $n=7,8$ 随机档 $38$ 例）'
assert t.count(a) == 1
t = t.replace(a, b, 1)
c = '十族 $90$ 三元组零负'
d = '十族 $128$ 三元组零负'
assert t.count(c) == 1
t = t.replace(c, d, 1)
t = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', t, count=1)
def comp(x): return x.count('\n') + 1, len(x.encode('utf-8'))
TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB):
        t = tt
        break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t and '|' not in t and '\r' not in t
assert t.count('$$') % 2 == 0 and t.count(chr(9)) == 11
if not t.endswith('\n'):
    t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, ';', B0, '->', B1, '; delta', L1 - L0, B1 - B0)
