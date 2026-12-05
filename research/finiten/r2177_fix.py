# -*- coding: utf-8 -*-
"""Cosmetic fix: blank-line counts around '## 6' and '### 11.4'; refresh R2177-A deltas."""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2177.md'
BK2 = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2177fix.md'

A = '（Δ行 $+21$，ΔB $+2103$）\n\n\n\n'
A2 = '（Δ行 $+21$，ΔB $+2103$）\n\n\n'
B = '条件独立（边集不交）"。\n\n\n### 11.4'
B2 = '条件独立（边集不交）"。\n\n### 11.4'
OLDNUM = '（Δ行 $+20$，ΔB $+1323$）'


def main():
    assert os.path.exists(P) and os.path.exists(BK)
    shutil.copy2(P, BK2)
    s = io.open(P, encoding='utf-8', newline='').read()
    b = io.open(BK, encoding='utf-8', newline='').read()
    assert s.count(A) == 1, s.count(A)
    assert s.count(B) == 1, s.count(B)
    assert s.count(OLDNUM) == 1
    base = (s.replace(A, A2, 1).replace(B, B2, 1)
             .replace(OLDNUM, '（Δ行 $@@DL@@$，ΔB $@@DB@@$）', 1))

    def assemble(dl, db):
        return base.replace('@@DL@@', dl).replace('@@DB@@', db)

    dl, db = '0', '0'
    for _ in range(80):
        o = assemble(dl, db)
        d1, d2 = o.count('\n') - b.count('\n'), len(o) - len(b)
        if str(d1) == dl and str(d2) == db:
            break
        dl, db = str(d1), str(d2)
    o = assemble(dl, db)
    assert o.count('\n') - b.count('\n') == int(dl)
    assert len(o) - len(b) == int(db)
    assert o.count('|') == s.count('|')
    assert o.count('$') % 2 == 0
    assert o.count('\r') == 0 and o.count('\t') == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(o)
    o2 = io.open(P, encoding='utf-8', newline='').read()
    assert o2 == o
    print('cosmetic ok: vs pre_R2177 backup lines %+d bytes %+d; abs lines %d bytes %d'
          % (int(dl), int(db), o2.count('\n'), len(o2)))
    print('pipes=%d dollar_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
