# -*- coding: utf-8 -*-
import shutil, time
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
ts = time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, r'D:\Users\15272\Desktop\AI4MATH\logs\backups\随机图去环数.' + ts + '.md')
b = open(P, 'rb').read()
assert b[:3] == b'# \xe9' and b.count(b'\r\n') == 0
lines = b.decode('utf-8').split('\n')
n0, L0 = len(lines), len(b)
# 1) join R1618 body block into one line
i0 = next(i for i,l in enumerate(lines) if l.startswith('**R1618（'))
j = i0
while j+1 < len(lines) and lines[j+1].strip() != '':
    j += 1
nblk = j - i0 + 1
merged = ''.join(lines[k] for k in range(i0, j+1))
assert merged.count('(ii)') == 1 and '(vi)' in merged
lines[i0:j+1] = [merged]
# 2) remove misplaced ledger row, 3) reinsert after true R1617 row
i_led = next(i for i,l in enumerate(lines) if l.startswith('| R1618 |'))
row = lines[i_led]
del lines[i_led]
i_1617 = next(i for i,l in enumerate(lines) if l.startswith('| R1617 |'))
lines[i_1617+1:i_1617+1] = [row]
out = '\n'.join(lines)
open(P, 'wb').write(out.encode('utf-8'))
b2 = open(P, 'rb').read()
print('backup ok; lines', n0, '->', len(out.split('\n')), 'bytes', L0, '->', len(b2))
print('merged block lines', nblk, '-> 1, len', len(merged))
print('counts R1618', out.count('R1618'), 'ledger rows', out.count('| R1618 |'))
ls = out.split('\n')
for i,l in enumerate(ls):
    if l.startswith('**R1618') or l.startswith('| R1617 |') or l.startswith('| R1618 |') or l.startswith('| R1616 |'):
        print('line', i+1, 'len', len(l), '|', l[:30])
