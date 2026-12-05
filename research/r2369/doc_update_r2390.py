# -*- coding: utf-8 -*-
"""Atomic document update for round R2390 (context-tight, minimal)."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2390.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'

RBLOCK = r'''**R2390-A（收缩归纳候选 $\partial_e\Phi\ge2(1+t)\Phi(G/e)$ 的否证；`FALSE`）**：
(i) 候选：对非终端边 $e$，若 $\partial_e\Phi\ge2(1+t)\Phi(G/e)$，则由"$\Phi(G/e)\ge0$（归纳假设）$\Rightarrow\partial_e\Phi\ge0$"可把 $\mathcal K$ 归约为逐边并配 R2344/R2388 的基线，从而闭合。该式在 $K_4$ 型核图（$e=(3,4)$、两端各接 $0,1,2$）上成立（差 $468t^5+426t^4+152t^3+26t^2+2t\succeq0$）。
(ii) 否证（新，`FALSE`）：另两例中差不逐系数非负。$E=\{(0,1),(1,2),(0,2),(0,3),(1,3),(1,4),(2,4),(3,4)\}$ 与 $E=\{(0,3),(1,3),(2,4),(3,4),(0,4)\}$、$e=(3,4)$ 均给出含负系数的差（$G/e$ 的 $\Phi$ 分别为 $t(100t^3+72t^2+17t+1)$ 与 $2t^2(t+1)(2t+1)$）。故"收缩归纳"不是普适恒等式，路线关闭。
(iii) 残余：非终端边的对偶交叉和仍为唯一义务（R2385-A(iii)）；单例成立不构成证据。
适用条件：三例均 $n=5$，可逐项复核。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py`、`u_gram_psd.class_polys`、`dc_induction`；三例逐系数判定。
(Δ行 +{DL}, ΔB +{DB})
'''

def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db))
    i = s.index(A_RBLOCK)
    return s[:i] + rblock + '\n' + s[i:]

def main():
    raw = io.open(DOC, encoding='utf-8', newline='').read()
    old_lines = raw.count('\n')
    old_bytes = len(raw.encode('utf-8'))
    shutil.copy2(DOC, BACK)
    dl, db = 0, 0
    for _ in range(10):
        cand = build(raw, dl, db)
        ndl = cand.count('\n') - old_lines
        ndb = len(cand.encode('utf-8')) - old_bytes
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    final = build(raw, dl, db)
    assert final.count('### 2.5 三枚障碍与同源核') == 1
    assert final.count('R2390-A') >= 1
    assert final.count('|') == raw.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK', final.count('\n'), len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
