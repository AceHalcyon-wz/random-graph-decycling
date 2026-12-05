import io, re
P = '随机图去环数.md'
t = io.open(P, encoding='utf-8', newline='').read()
L = t.count('\n') + 1
B = len(t.encode('utf-8'))
print('lines', L, 'bytes', B)
print('pipes', t.count('|'), 'CR', t.count(chr(13)), 'tabs', t.count(chr(9)), 'dollar2', t.count('$$'), 'dollar2 even', t.count('$$') % 2 == 0)
for tag in ['R2133-A', 'R2134-A', 'R2135-A', 'D-360']:
    print(tag, 'blocks', sum(1 for l in t.split('\n') if l.startswith('**' + tag)))
print('frontier:', [l[:36] for l in t.split('\n') if l.startswith('最新 R')][:1])
print('stats line:', re.findall(r'文档统计：\d+ 行 / \d+ B。', t)[:1])
print('review blocks:', t.count('**审稿结论（'))
print('R2133-A vi legality phrase:', '允许把 $A\\subseteq G\\setminus F$ 搬到 $F$' in t)
print('queue label:', [l[:24] for l in t.split('\n') if l.startswith('（2026-11-02 十')][:3])
