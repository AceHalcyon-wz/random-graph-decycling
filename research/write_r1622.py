# -*- coding: utf-8 -*-
import shutil, time, sys
P = 'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
T = 'D:/Users/15272/Desktop/AI4MATH/research/r1622_text.txt'
raw = open(T, 'r', encoding='utf-8').read()
blocks = raw.split('\n@@@\n')
assert len(blocks) == 4, len(blocks)
body, ledger, appendix, append = [b.replace('@@BT@@', chr(96)) for b in blocks]
for name, s in [('body', body), ('ledger', ledger), ('appendix', appendix), ('append', append)]:
    assert '\r' not in s and '\n' not in s, name
    print(name, 'len', len(s))

b = open(P, 'rb').read()
cr0 = b.count(b'\r')
lines = b.split(b'\n')
dec = [l.decode('utf-8') for l in lines]

def find(prefix):
    return [i for i, s in enumerate(dec) if s.startswith(prefix)]

A = find('**R1621（(A4) 结构层内部解剖')
B = find('| R1621 | (A4) 结构层内部解剖')
C = find('| R1621 | 见正文（结构层内部：')
D = find('- **剩余硬步**')
print('A', A, 'B', B, 'C', C, 'D', D)
assert len(A) == 1 and len(B) == 1 and len(C) == 1 and len(D) == 1
ia, ib, ic, id_ = A[0], B[0], C[0], D[0]
assert 'R1622' not in b.decode('utf-8', errors='replace')

# append to the hard-step line
dec[id_] = dec[id_] + append

# descending insertion
for idx, s in sorted([(ia, body), (ib, ledger), (ic, appendix)], key=lambda x: -x[0]):
    lines.insert(idx + 1, s.encode('utf-8'))

out = b'\n'.join([l if isinstance(l, bytes) else l.encode('utf-8') for l in lines])
assert out.count(b'\r') == cr0, (out.count(b'\r'), cr0)
ts = time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, 'D:/Users/15272/Desktop/AI4MATH/logs/backups/随机图去环数.%s.md' % ts)
open(P, 'wb').write(out)
print('written: bytes %d -> %d, lines %d -> %d, CR %d, backup ts %s' % (len(b), len(out), len(lines) - 3 + 3, len(lines), out.count(b'\r'), ts))
