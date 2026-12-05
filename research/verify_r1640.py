import re, sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
lines=raw.split(b'\n')
print('bytes=%d lines=%d CR=%d' % (len(raw), len(lines), raw.count(b'\r')))
texts=[l.decode('utf-8', 'replace') for l in lines]
titles=[(i+1, m.group(1)) for i, l in enumerate(texts) for m in [re.match(r'^\*\*(R\d+)（', l)] if m]
nums=[t[1] for t in titles]
print('R titles=%d unique=%d max=%s' % (len(titles), len(set(nums)), max(nums, key=lambda s: int(s[1:]))))
dups=[x for x in set(nums) if nums.count(x) > 1]
print('dups', dups)
pos=[i+1 for i, l in enumerate(texts) if 'R1640' in l]
print('R1640 occurrences=%d at lines %s' % (len(pos), pos))
i_body=pos[0] if pos else None
# locate body/ledger/appendix precisely
b=[i+1 for i,l in enumerate(texts) if l.startswith('**R1640（')]
lg=[i+1 for i,l in enumerate(texts) if l.startswith('| R1640 | (A4)')]
ap=[i+1 for i,l in enumerate(texts) if l.startswith('| R1640 | 见正文')]
print('body=%s ledger=%s appendix=%s' % (b, lg, ap))
for nm, idx in (('body', b), ('ledger', lg), ('appendix', ap)):
    for i in idx:
        L = texts[i-1]
        nd = L.count('$')
        bad = [c for c in L if ord(c) < 32]
        print('  %s line %d len=%d pipes=%d dollars=%d ctrl=%d' % (nm, i, len(L), L.count('|'), nd, len(bad)))
hard=[i+1 for i,l in enumerate(texts) if l.startswith('- **剩余硬步**')]
for i in hard:
    print('hardstep line %d len=%d hasR1640=%s' % (i, len(texts[i-1]), 'R1640' in texts[i-1]))
print('residual @@=%d' % raw.count(b'@@'))
