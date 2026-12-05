# -*- coding: utf-8 -*-
"""Atomic document update for round R2386 (context-tight, minimal)."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2386.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2385-A。P1a 未达成'
A_QHEAD = '当前队首（R2385-A 后）'

RBLOCK = r'''**R2386-A（逐边判据在 $n=8,9$ 的加宽证据；`COMPUTATIONALLY_VERIFIED`）**：
(i) 扫描（新）：$n=8,9$、$m\le12$ 的随机图上共 $161$ 条边（其中 $60$ 条非终端边），在 $t=k/4$（$k=1..12$）网格上 $\partial_e\Phi\ge0$ 零负例；结合 R2371-A（$n\le7$）与 R2381-A/R2383-A 的内部边闭式，逐边判据的证据面扩到 $n\le9$、$m\le12$。
(ii) 归属（`PROVED`）：非终端边项的负例若出现，将同时推翻 $\Phi'\ge0$ 与逐边判据；本扫描未找到，但不构成证明。非终端边求和非负仍为唯一剩余义务（R2385-A(iii)）。
适用条件与残余：网格值判据、非符号判据；样本 $24$ 图；不得据此升 `PROVED`。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py`；JSON 不新落盘（网格值可复算）。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2386-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2386-A：逐边判据在 $n=8,9$、$m\le12$ 上零负例（$161$ 边，其中 $60$ 条非终端），证据面扩到 $n\le9$；非终端边求和非负仍为唯一剩余义务。

路线状态：内部边八情形闭合（R2384-A）、单收缩闭式（R2385-A）、两条普适单面不等式（R2377-A）、常数 $2$（R2374-A）；$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架均判死。

下一步（§10.5 队首）：① 非终端边求和非负；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db))
    i = s.index(A_RBLOCK)
    s = s[:i] + rblock + '\n' + s[i:]
    j = s.index(A_STATUS)
    k = s.index(A_001, j)
    s = s[:j] + STATUS + s[k:]
    j = s.index(A_QHEAD)
    k = s.index('\n', j)
    newq = '当前队首（R2386-A 后）：① 非终端边求和非负（唯一剩余义务；R2385-A(iii) 的对偶交叉和，按 R2341-A 复合律并入）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\\mathrm{LS}_R$ 显号证书。'
    s = s[:j] + newq + s[k:]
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
    assert final.count('R2386-A') >= 2
    assert final.count('|') == raw.count('|')
    assert '\r' not in final and '\t' not in final
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK', final.count('\n'), len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
