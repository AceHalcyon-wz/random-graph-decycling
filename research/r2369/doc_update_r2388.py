# -*- coding: utf-8 -*-
"""Atomic document update for round R2388 (context-tight)."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2388.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'

RBLOCK = r'''**R2388-A（悬垂非终端边的值级恒等式与 $\mathcal K$ 核约化；`PROVED`）**：
(i) 值级恒等式（新，`PROVED`）：$e=xy$ 两端非终端且 $y$ 度为 $1$，边权 $w_e$ 独立、其余为 $t$，则对一切 $w_e\ge0$
$$\Phi(G;w_e)=(1+w_e)^2\,\Phi(G-e).$$
(ii) 证明：$y$ 只接 $e$ 且非终端，故每个类的计数满足 $Z_\pi(G)=(1+w_e)Z_\pi(G-e)$（森林中 $e$ 可有可无且不影响终端连通），两侧因子各乘 $(1+w_e)$ 即得；对 $w_e$ 求导即得 R2387-A 的导数形 $2(1+w_e)\Phi(G-e)$。
(iii) 核约化（`PROVED`）：逐条剥离悬垂非终端边得 $\Phi(G)=(1+t)^{2k}\Phi(G_0)$，其中 $G_0$ 为"所有非终端顶点度 $\ge2$"的核、$k$ 为剥离条数；故 $\mathcal K$ 等价于该核族上的 $\Phi\ge0$，且剥离因子恒正。
(iv) 门：$G=\{(0,1),(1,2),(0,2),(0,3),(3,4)\}$、$e=(3,4)$：两侧同为 $t(1+t)^5$，残差 $0$。
适用条件：要求悬垂端与另一端都非终端；$y$ 为终端时退化为 R2381-A/R2383-A 的已闭情形。剩余义务仍是非终端边（两端度 $\ge2$）的对偶交叉和。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py`；单例逐项对撞（残差 $0$）。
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
    assert final.count('R2388-A') >= 1
    assert final.count('|') == raw.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK', final.count('\n'), len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
