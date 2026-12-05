# -*- coding: utf-8 -*-
"""Final: restore '+' in R2177-A delta line; refresh 12.10 line-count statistic."""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2177.md'
BK2 = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2177fix2.md'

OLDNUM = '（Δ行 $18$，ΔB $1319$）'
OLDST = '本文统计：约 2300 行'
NEWST = '本文统计：约 2390 行'


def main():
    assert os.path.exists(P) and os.path.exists(BK)
    shutil.copy2(P, BK2)
    s = io.open(P, encoding='utf-8', newline='').read()
    b = io.open(BK, encoding='utf-8', newline='').read()
    assert s.count(OLDNUM) == 1, s.count(OLDNUM)
    assert s.count(OLDST) == 1, s.count(OLDST)
    base = s.replace(OLDNUM, '（Δ行 $+@@DL@@$，ΔB $+@@DB@@$）', 1)
    base = base.replace(OLDST, NEWST, 1)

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
    print('final ok: vs pre_R2177 backup lines %+d bytes %+d; abs lines %d bytes %d'
          % (int(dl), int(db), o2.count('\n'), len(o2)))
    print('pipes=%d dollar_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
