import io, shutil

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_rev1967.md'
ANCHOR = '## 12 当前状态、依赖地图与下一步'

REVIEW = r'''**R1967 对抗审查（R1963–R1966 弧：比值门硬化、第二壳任意边对、$(BL)$ 逐壳分解）.**

档次：把 $(BL)$ 拆成逐壳族 $(BL)_k$（$[t^{2n-4-k}](t\Phi)=H_k(H)-H_k(H-g)+H_k(H/g)$），给出"shell $0$ 已证（R1857-A）、shell $1$ 电学显式（R1959-A）、shell $\ge2$ 需 $\tau_{k+1}$"的精确分层；第二壳电学化推广到任意边对并闭合不相交分支的退化类（$K_n$ 对边 $n=4..8$ 全为平方）；$40/21$ 比值门硬化到 $65\,788$ 例并排除加边/加点单调性归约；发现并记录引擎陷阱 D-312。是"结构分层 $+$ 证据硬化"的净增，但本弧没有证明任何新的不等式。
硬伤：① 除 $(BL)_0$ 外全部 $(BL)_k$ 未证；② $40/21$ 门无证明，且为 $(BL)_1$ 的充分条件而非等价；③ 第 $\ge2$ 壳的 $\tau_{k+1}$ 障碍未绕过（RSW 只给 $\tau_2$）；④ 一次自然的"去假设"闭式（$H_1=\tau^2[-f/2+2u^2(Q_G+Q_{ef})]$）被 $1830/1842$ 例证伪（R1967-A），说明 Hu 残差不是 $u^2(Q_G+Q_{ef})$ 型，电学"去假设"需要新的结构项；⑤ 全部为系数级（形式 $t$），到 P1a 仍走条件链 $(BL)\Rightarrow\Delta\succeq0\Rightarrow$ Kahn。
升档路径：① 用 R1857-A 的 Schur 余方法处理 $(BL)_1$——把 $H_1(X)$ 写成 $(\tau,\tau_2)$ 数据的二次型，检验 Schur 余是否非负；② 把 $40/21$ 门降为 $(BL)_1$ 的推论而非独立靶；③ 第 $\ge2$ 壳寻找 $\tau_3$ 的 Moore–Penrose 型公式（若不存在，则本路线在壳 $\ge2$ 永久受阻，应转回 $\Delta$ 的平方和恒等式）。

'''

def main():
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    assert t.count(ANCHOR) == 1
    t = t.replace(ANCHOR, REVIEW + ANCHOR)
    stats_old = '文档统计：2122 行 / 573855 B。'
    assert t.count(stats_old) == 1
    t = t.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    for _ in range(40):
        tt = t.replace('@@L@@', str(L)).replace('@@B@@', str(B))
        L2 = tt.count('\n') + 1
        B2 = len(tt.encode('utf-8'))
        if (L2, B2) == (L, B):
            break
        L, B = L2, B2
    t = tt
    assert '@@' not in t
    assert t.count('|') == 0
    assert t.count('$$') % 2 == 0
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines, L, L - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, B, B - old_bytes))


if __name__ == '__main__':
    main()
