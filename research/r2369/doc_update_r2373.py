# -*- coding: utf-8 -*-
"""Atomic document update for round R2373."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2373.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2372-A。P1a 未达成'
A_QHEAD = '当前队首（R2372-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2373-A（"恒等＋单边交换"传输的单射 no-go（显式见证）、规则无关性与终端边不等式的无定性；no-go `PROVED`，证据 `COMPUTATIONALLY_VERIFIED`）**：
(i) no-go（`PROVED`，显式见证）：取 $G$ 的边 $\{(0,1),(0,3),(2,3)\}$、终端 $u=0,v=1,w=2$、$F=\varnothing$、$G=\{(0,1),(0,3),(2,3)\}$。此时 $F\in Z_1$（三终端平凡分离）、$G\ni e=(0,1)$、且 $w\sim_Gu$。$u$–$w$ 路径为 $0$–$3$–$2$，其非 $e$ 边为 $(0,3)$ 与 $(2,3)$，两端点在 $F$ 中分属不同分量（$F$ 无边），两候选皆合法；而 $F+(0,3)$ 与 $F+(2,3)$ 均为"单边、三终端全分离"的森林，即 $F+h\in Z_1$。故像 $(F+h,G-h)$ 自身满足 $F+h\in Z_1$、$G-h\ni e$、$w\nsim_{G-h}u$，即像本身是定义域元素，被恒等分支映到自身，该像至少两个原像。
(ii) 规则无关性（`COMPUTATIONALLY_VERIFIED`）：$466$ 例中"forced"硬对（每个合法 $h$ 都使 $F+h\in Z_1$）共 $3852$ 个；把选边规则改为"优先选使 $F+h\notin Z_1$"，纤维统计不变（多纤维例 $291/466$，纤维上界 $3$）。
(iii) 路线判决（`PROVED`）：任何"易对取恒等、硬对单边交换"的传输都不可能单射，故 R2372-A(iii) 的规范截面路径关闭；证 (TE) 需带标记余域（一位区分恒等／交换）或多边搬移。
(iv) 无定性（`COMPUTATIONALLY_VERIFIED`）：$81$ 张随机 $n=6..8$、$m\le11$ 图上 (TE) 无反常且逐系数非负（$0$ 负系数）。
适用条件与残余：no-go 只针对"恒等＋单边交换"族，不排除其它注入结构；见证为 $5$ 顶点实例、可逐项复核；(iv) 为有限族证据，不升 `PROVED`。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/exchange_leave_z1.py`、`exchange_rules.py`、`exchange_map.py` 与 `decycling_results/finiten/r2372_exchange_map.json`；forced 判定按"所有合法 $h$ 的交集"逐对核验；见证的五条约束与两候选逐项列出。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2373-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2373-A：证"易对取恒等、硬对单边交换"的传输不可能单射——显式 $5$ 顶点见证（$G=\{(0,1),(0,3),(2,3)\}$、$F=\varnothing$）显示两个合法交换像都落在 $Z_1$，故像本身是定义域元素而被恒等分支映到自身；$466$ 例中此类 forced 硬对 $3852$ 个，改选边规则不改变纤维统计（多纤维 $291/466$、上界 $3$）。故 R2372-A(iii) 的规范截面路径关闭，需带标记余域或多边搬移。

路线状态：$\mathcal T$ 载体由 R2369-A(v) 关闭；$p_ap_b\ge p_n$ 由 R2370-A(v) 否证；逐边判据（R2371-A）—终端边等价形（R2372-A）—单射 no-go（R2373-A）为当前唯一主链；(TE) 本身在 $81$ 张 $n=6..8$ 随机图上无反常。

下一步（§10.5 队首）：① 以带标记余域或多边搬移重证 (TE)；② 稳定 BP 不动点存在性下重建 P 扇率级参照并判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2373-A 后）：① 终端边不等式 (TE) 的新传输——"恒等＋单边交换"已被 R2373-A 的显式见证否证，须改为带标记余域（一位区分恒等／交换）或一次搬移两条边，使像与定义域不相交；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。R2373-A 把 R2372-A 的纤维问题升级为"传输族 no-go"，故非终端边四端耦合形仍在其后。'''

REVIEW = r'''R2373 弧审稿结论（顶刊审稿人）：no-go 有效，路线降级正确。通过部分：见证是最小可能的——$F=\varnothing$ 使所有顶点自成分量，故任意路径边都是跨分量边，两候选必然合法；而单边森林必分离三终端，故 $F+h\in Z_1$ 恒成立，像必落回定义域。这说明"恒等＋单边交换"的非单射不是选边技术问题，而是结构性的：硬对交换后"$w$ 与 $u$ 分离"由构造保证，恰使像满足定义域的另一半条件。硬伤两条：其一，(iii) 的判决只覆盖单边搬移，作者须避免把它读成"传输法整体不可行"；其二，(iv) 的 $81$ 例无反常不能替代 (TE) 的证明，且随机族偏向稀疏，稠密小图的系数级数据仍来自 $466$ 例族。升档路径：先做"两处搬移"的最小实验——把 $h_1$（$u$–$w$ 路径上的跨分量边）与 $h_2$（$F$ 中与 $w$ 分量相邻的边）同时互换，使像的 $F$-部分含两条新边而 $G$-部分缺两条，检验其是否与定义域层不相交且单射；若仍碰撞，则问题在"标记位数"而非搬移数。改进以两处搬移的层隔离通过审查为准。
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
    assert final.count('R2373-A') >= 3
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
