# -*- coding: utf-8 -*-
"""Atomic document update for round R2375."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2375.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2374-A。P1a 未达成'
A_QHEAD = '当前队首（R2374-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2375-A（(TE) 的三量对照与"无中间量"no-go；恒等式与排序判据 `PROVED`，门 `COMPUTATIONALLY_VERIFIED`）**：
(i) 三量与恒等式（`PROVED`）：记 $a=\Pr_H[z\nsim w]$、$b=\Pr_G[w\nsim u]$、$c=Z_1(G)/Z_A(G)$。由"含 $e$ 森林 ↔ $H$ 森林"双射与类同一化，$a=\Pr_G[w\nsim u,\ w\nsim v\mid e\in F]$，而 $c=\Pr_G[w\nsim u,\ w\nsim v\mid u\nsim v]$。故 (TE) $\iff a\ge c$，两端都是"互补条件化"下的同一事件 $C=\{w\nsim u,\ w\nsim v\}$ 的条件概率（条件 $e\in F$ 迫使 $u\sim v$，条件 $u\nsim v$ 恰相反）。
(ii) 排序数据（`COMPUTATIONALLY_VERIFIED`，$466$ 图乘 $4$ 个 $t$ 点共 $1864$ 个判定）：$a\ge c$ 零违例（与 (TE) 相容）；$a\ge b$ 违例 $1352$；$b\ge c$ 违例 $1352$（即 R1827-A 的正相关在此表现为 $c\ge b$ 常见）。
(iii) no-go（`PROVED`，基于 (ii) 的显式违例）：不存在"两段链"证明——$a\ge b\ge c$ 与 $a\ge b,\ b\ge c$ 都在 $1864$ 点中大量失败；唯一普遍成立的序就是目标本身 $a\ge c$。故 (TE) 不能由"无条件比较 + FKG 正相关"拼出。
(iv) 结论（路线判决）：(TE) 只能靠直接比较两个互补条件化的条件概率；现有可行机制只有 R2374-A 的链搬移（给出常数 $2$）。下一步须在链搬移上做规范化反解，或寻找不依赖注入的新机制（如以 $e$ 为分割点的删—缩递推）。
适用条件与残余：(i) 对一切 $G$ 与 $t>0$ 成立；(ii)(iii) 的证据限于 $5$ 顶点、$m\le7$、含 $uv$ 的图族与四个 $t$ 点，故 (iii) 的普遍性表述只在"该族内无中间量"意义上成立；一般图的中间量是否可能成立未证。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/chain_leave_z1b.py` 的三量脚本段与 `decycling_results/finiten/r2372_exchange_map.json`；三量以与 (TE) 同一套精确计数计算，$t$ 点取 $1/2,1,2,3$。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2375-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2375-A：把 (TE) 写成互补条件化比较 $a\ge c$（$a=\Pr_H[z\nsim w]=\Pr_G[C\mid e\in F]$、$c=\Pr_G[C\mid u\nsim v]$，$C=\{w\nsim u,w\nsim v\}$）；$1864$ 个判定点上 $a\ge b$ 与 $b\ge c$ 各违例 $1352$，故"无条件比较 + FKG"两段链不成立，唯一普遍序即目标本身。

路线状态：$\mathcal T$ 载体由 R2369-A(v) 关闭；$p_ap_b\ge p_n$ 由 R2370-A(v) 否证；主链 R2371-A $\to$ R2372-A $\to$ R2374-A（常数 $2$）$\to$ R2375-A（无中间量）。剩余唯一缺口是把常数 $2$ 降到 $1$。

下一步（§10.5 队首）：① 链搬移的规范化反解（或等价地 $a\ge c$ 的直接机制）；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2375-A 后）：① (TE) 的常数 $2\to1$：链搬移的规范化反解，或直接机制（以 $e$ 为分割点的删—缩递推把 $a\ge c$ 化为单图两类的比值比较）；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。R2375-A 关闭了"无条件比较 + FKG"两段链，故 (TE) 只余直接机制一条。'''

REVIEW = r'''R2375 弧审稿结论（顶刊审稿人）：三量对照成立、无中间量判决成立、闭合度未增。通过部分：把 (TE) 精确写成两个互补条件化的条件概率比较（$e\in F$ 对 $u\nsim v$），是迄今最干净的表述；$a\ge b$ 与 $b\ge c$ 各 $1352/1864$ 违例，直接否掉了"先无条件、再 FKG"的两段链，也解释了为何此前所有"正相关"路线都停在重述。硬伤两条：其一，(iii) 只在有限族上否掉中间量，作者不得写成"中间量普遍不存在"；其二，本弧没有数值增量（仍是常数 $2$），其价值是排除一条思路。升档路径：把 $a\ge c$ 的右端按"$u$–$v$ 分离的森林"展开为对 $G^-=G-uv$ 的条件测度，并将左端写成 $G^-$ 上同一测度的比值；两者若只差一个"$e$ 权重"因子，则可归约为单图比值比较（这正是 R2372-A 收缩形的另一读法）。改进以该归约通过审查为准。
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
    s = s[:j] + QHEAD + s[k:]
    j = s.index(A_12)
    s = s[:j] + REVIEW + '\n' + s[j:]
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
    assert final.count('R2375-A') >= 3
    assert final.count('|') == raw.count('|')
    assert '\r' not in final and '\t' not in final
    for ln in (STATUS + QHEAD + REVIEW).split('\n'):
        assert ln.count('$') % 2 == 0, ln[:50]
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK lines', final.count('\n'), 'bytes', len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
