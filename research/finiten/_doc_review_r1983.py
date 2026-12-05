import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_review_r1983.md'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

REVIEW = r'''**R1983 对抗审查（$\Phi$ 的纯-$H$ 括号、单圈闭式与三事件形）.**

档次：本弧把 $(BL)$ 的主泛函重写为纯 $H$ 的四项 Plücker 括号（R1981-A，$364/364$）与三事件概率形（R1982-A），并给出单圈族全程闭式（R1983-A，$286/286$），使 $(BL)$ 在整个单圈族无条件成立、仙人掌族门 $250/250$ 零违例。属“结构重写加无限族闭环”级净增；一般图仍开。
硬伤：① 纯-$H$ 括号仍是四个乘积之差，无逐项非负分解（R1978-A 的 $E_i$ 判否即此）；② 单圈闭式依赖“圈成员”分类，二圈以上失效（随机样本给不可约多项式）；③ 仙人掌的一般位置（$e,f$ 与 $g$ 异块）只有门、未写成证明；④ 三事件形含 $P(e\wedge f\wedge g)$，FKG 方向相反，不能直接套用；⑤ 全部门限于稀疏档（$m\le13$ 或 $n\le10$），稠密对抗未做；⑥ `phi_convention.five_term` 与直接式在部分标号下不符（D-313），旧门若用临时收缩标号需复跑。
升档路径：① 用 R1878-A 的割点乘性把仙人掌按块归约并写全证明（同块已在 R1983-A 内，异块需单独处理）；② 二圈族（$\theta$ 图、哑铃）先求闭式，观察第二个圈如何贡献；③ 三事件形按 $g$ 条件化分解（$P(\cdot\mid g\notin F)$ 与 $g\in F$ 两支）。

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    assert t.count(ANCHOR12) == 1
    assert t.count('**R1983 对抗审查') == 0
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    old_stats = '文档统计：2321 行 / 605566 B。'
    assert t.count(old_stats) == 1
    t = t.replace(old_stats, '文档统计：@@L@@ 行 / @@B@@ B。')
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
