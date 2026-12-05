# -*- coding: utf-8 -*-
"""Atomic document update for round R2389 (context-tight)."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2389.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'

RBLOCK = r'''**R2389-A（R2388-A 因子化的适用域判决：显式反例；`PROVED`-no-go）**：
(i) 反例（新，`PROVED`）：$G=\{(0,1),(1,2),(0,2),(0,3),(1,3)\}$、$e=(0,3)$。删 $e$ 后三终端仍连通（$0\sim1\sim2$），但
$$\Phi(G)-(1+t)^2\Phi(G-e)=-t^6-5t^5-6t^4-2t^3\ne0,$$
故"删边后三终端仍连通"**不是** R2388-A 因子化的充分条件。
(ii) 机制：$e$ 与 $(1,3)$ 可在同一森林内合成 $0\sim3\sim1$ 的 $u$–$v$ 路径，从而改变类；悬垂边（一端度 $1$）无此可能，因为叶端不参与任何终端间路径。
(iii) 判决：因子化 $\Phi(G;w_e)=(1+w_e)^2\Phi(G-e)$ 仅对悬垂边（一端度为 $1$、两端非终端）成立，不得推广到"终端侧 $(G-e)$ 中终端仍连通"的一般边；R2388-A(iii) 的核约化只剥离悬垂边。
适用条件：判定只需一次森林枚举，可复核。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py`；反例残差多项式已逐项列出。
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
    assert final.count('R2389-A') >= 1
    assert final.count('|') == raw.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK', final.count('\n'), len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
