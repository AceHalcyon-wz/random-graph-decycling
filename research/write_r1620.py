# -*- coding: utf-8 -*-
# write_r1620.py : insert R1620 (body + ledger row + appendix index row) and append the
# R1620 narrowing clause to the "remaining hard step" line of section 8.5.
# Rules (learned the hard way): bytes only, split on b"\n"; the file legitimately contains
# 104 bare CR bytes, so never open it in text mode (universal newlines would shift all rows).
import shutil, time
P = '随机图去环数.md'
raw = open('research/r1620_text.txt', encoding='utf-8').read()
blocks = [b for b in raw.split('\n@@@\n')]
assert len(blocks) == 4, len(blocks)
body, ledger, appendix, append = [b.strip('\n') for b in blocks]
for t in (body, ledger, appendix, append):
    assert '\r' not in t, 'CR in new text'
    assert '\n' not in t, 'LF in new text'

data = open(P, 'rb').read()
lines = data.split(b'\n')
n0 = len(lines)
cr0 = data.count(b'\r')
assert cr0 == 104, cr0

def find(pred):
    hits = [i for i, ln in enumerate(lines) if pred(ln.decode('utf-8', 'replace'))]
    assert len(hits) == 1, ('anchor not unique', hits)
    return hits[0]

i_body = find(lambda s: s.startswith('**R1619（'))
i_led = find(lambda s: s.startswith('| R1619 | (A4)'))
i_app = find(lambda s: s.startswith('| R1619 | 见正文'))
i_hard = find(lambda s: '剩余硬步' in s)
print('anchors (0-based): body=%d led=%d app=%d hard=%d' % (i_body, i_led, i_app, i_hard))

new = list(lines)
new[i_hard] = new[i_hard] + append.encode('utf-8')
for i, t in sorted([(i_body, body), (i_led, ledger), (i_app, appendix)], reverse=True):
    new.insert(i + 1, t.encode('utf-8'))

out = b'\n'.join(new)
assert out.count(b'\r') == cr0, out.count(b'\r')
assert len(new) == n0 + 3, (len(new), n0)
ts = time.strftime('%Y%m%d_%H%M%S')
bak = 'logs/backups/随机图去环数.%s.md' % ts
shutil.copy2(P, bak)
open(P, 'wb').write(out)
print('backup:', bak)
print('bytes %d -> %d (+%d); lines %d -> %d; CR %d (unchanged)' % (len(data), len(out), len(out) - len(data), n0, len(new), out.count(b'\r')))
for i, t in [(i_app + 1, appendix), (i_led + 1, ledger), (i_body + 1, body)]:
    print('  inserted at line %d (len %d)' % (i + 1, len(new[i].decode('utf-8'))))
