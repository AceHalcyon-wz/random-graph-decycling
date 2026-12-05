import io
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
bad = '@' + chr(92) + '@'
assert t.count(bad) == 1, t.count(bad)
t = t.replace(bad, '000000', 1)
B = len(t.encode('utf-8'))
t = t.replace('000000', str(B), 1)
B2 = len(t.encode('utf-8'))
assert B2 == B
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', t.count('\n'), 'bytes', B2)
line = [ln for ln in t.split('\n') if '文档统计' in ln][0]
print(line[-60:])
