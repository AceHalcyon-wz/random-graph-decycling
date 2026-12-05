# -*- coding: utf-8 -*-
# write_r1621.py : insert R1621 (body + ledger row + appendix index row) and append the
# R1621 clause to the "remaining hard step" line of section 8.5.
# Rules: bytes only, split on b"\n"; the file legitimately contains 104 bare CR bytes.
import shutil, time
P = '随机图去环数.md'
raw = open('research/r1621_text.txt', encoding='utf-8').read()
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

i_body = find(lambda s: s.startswith('**R1620（'))
i_led = find(lambda s: s.startswith('| R1620 | (A4)'))
i_app = find(lambda s: s.startswith('| R1620 | 见正文'))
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
