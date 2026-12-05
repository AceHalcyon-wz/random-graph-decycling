# -*- coding: utf-8 -*-
"""R2173 fix: make the layer-sum no-go sentence precise, and refresh the (dl, db)
numbers inside R2173-A so they equal the true whole-file delta vs pre_R2173 backup.
"""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2173.md'
BK2 = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2173fix.md'

OLD = r'于是任何"层和加 Markov"界 $N_{k_{\max}}\le\sum_{k\in W}\mathbb E[N_k]$（$W\supseteq\{k_{\max}\}$）若 $W$ 含距离 $\delta n$ 的层，其右端 $\ge e^{\kappa nh(\delta/\kappa)}$，只能证 $P(N_{k_{\max}}\ge t)\le e^{\kappa nh(\delta/\kappa)}/t$，对 $t=e^{\varepsilon n}$ 与 $\varepsilon<\kappa h(\delta/\kappa)$ 失效。'
NEW = r'于是任何"层和加 Markov"界（形如 $P(N_{k_{\max}}\ge t)\le\mathbb E[\sum_{k\in W}N_k]/t$，$W\supseteq\{k_{\max}\}$）若 $W$ 含距离 $\delta n$ 的层，则 $\mathbb E[\sum_{k\in W}N_k]\ge\binom{k_{\max}}{\delta n}=e^{\kappa nh(\delta/\kappa)(1+o(1))}$（因 $N_{k_{\max}-\delta n}$ 逐实现不低于该值），故右端在 $t=e^{\varepsilon n}$、$\varepsilon<\kappa h(\delta/\kappa)$ 时大于 $1$，该界为空。'
OLDNUM = '（Δ行 $+22$，ΔB $+3211$）'


def main():
    assert os.path.exists(P) and os.path.exists(BK)
    shutil.copy2(P, BK2)
    s = io.open(P, encoding='utf-8', newline='').read()
    b = io.open(BK, encoding='utf-8', newline='').read()
    assert s.count(OLD) == 1, s.count(OLD)
    assert s.count(OLDNUM) == 1, s.count(OLDNUM)
    # template: sentence fixed + numbers replaced by placeholders
    base = s.replace(OLD, NEW, 1).replace(OLDNUM, '（Δ行 $@@DL@@$，ΔB $@@DB@@$）', 1)

    def assemble(dl, db):
        return base.replace('@@DL@@', dl).replace('@@DB@@', db)

    dl, db = '0', '0'
    for _ in range(80):
        out = assemble(dl, db)
        d1, d2 = out.count('\n') - b.count('\n'), len(out) - len(b)
        if str(d1) == dl and str(d2) == db:
            break
        dl, db = str(d1), str(d2)
    out = assemble(dl, db)
    assert out.count('\n') - b.count('\n') == int(dl)
    assert len(out) - len(b) == int(db)
    assert out.count('|') == s.count('|')
    assert out.count('$') % 2 == 0
    assert out.count('\r') == 0 and out.count('\t') == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(out)
    o2 = io.open(P, encoding='utf-8', newline='').read()
    assert o2 == out
    print('fix ok: vs backup lines %+d bytes %+d; abs lines %d bytes %d'
          % (int(dl), int(db), o2.count('\n'), len(o2)))
    print('pipes=%d dollars_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
