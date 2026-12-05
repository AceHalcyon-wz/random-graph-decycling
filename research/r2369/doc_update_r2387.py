# -*- coding: utf-8 -*-
"""Atomic document update for round R2387 (context-tight)."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2387.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2386-A。P1a 未达成'

RBLOCK = r'''**R2387-A（非终端悬垂边的导数恒等式：$\partial_e\Phi=2(1+t)\Phi(G-e)$；`PROVED`）**：
(i) 定理（新，`PROVED`）：设 $e=xy$ 两端均非终端，且 $y$ 在 $G$ 中度为 $1$（悬垂）。则对一切 $t$，
$$\partial_e\Phi=2(1+t)\,\Phi(G-e).$$
(ii) 证明：$y$ 只接 $e$ 且非终端，故加／去 $e$ 不改变任何森林的终端类，于是对每个类 $\pi$ 有 $Z_\pi(G)=(1+t)Z_\pi(G-e)$、$\partial_eZ_\pi=Z_\pi(G-e)$；代入 $\partial_e\Phi=\partial_eZ_AZ_B+Z_A\partial_eZ_B-\partial_eZ_1Z-Z_1\partial_eZ$ 得 $2(1+t)[Z_AZ_B-Z_1Z]_{G-e}$。
(iii) 推论：此类边的逐边判据等价于 $\mathcal K$ 在 $G-e$ 上成立，故 $\mathcal K$ 可无损失地限制到"非终端顶点全为度 $\ge2$"的图；（同时悬垂非终端边可逐条剥离，因子 $2(1+t)$ 恒正）。
(iv) 门：$G$ 取 $\{(0,1),(1,2),(0,2),(0,3),(3,4)\}$、$e=(3,4)$：$\partial_e\Phi=2(1+t)\Phi(G-e)=2t(1+t)^4$，残差 $0$。
适用条件与残余：要求 $y$ 度为 $1$ 且两末端非终端；$y$ 为终端时不适用（此时属 R2381-A 的两条恒零边或 $uw$ 情形）。剩余义务仍是非终端边（度 $\ge2$ 端）的对偶交叉和。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py`；单例逐项对撞（残差 $0$）。
(Δ行 +{DL}, ΔB +{DB})
'''

def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db))
    i = s.index(A_RBLOCK)
    s = s[:i] + rblock + '\n' + s[i:]
    return s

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
    assert final.count('R2387-A') >= 1
    assert final.count('|') == raw.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK', final.count('\n'), len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
