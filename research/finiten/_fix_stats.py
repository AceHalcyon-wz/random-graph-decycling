import io
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
old = '1587 行 / 466523 B'
new = '1587 行 / 466635 B'
assert t.count(old) == 1, t.count(old)
t = t.replace(old, new, 1)
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('bytes', len(t.encode('utf-8')), 'lines', t.count('\n'))
