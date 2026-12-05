import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_review_r1988.md'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

REVIEW = r'''**R1988 对抗审查（R1984–R1988 弧：割点双侧归约、仙人掌闭环、$\theta$ 族门与旁观圈因子化）.**

档次：本弧把 $(BL)$ 的割点归约补全为两侧（R1984-A 异块 $\Phi=2Z(H_2)Z_{H_2/g}\Delta(H_1)$，两行因式分解），由之与 R1878-A、R1983-A 合并得仙人掌族 $(BL)$ 的完整证明（R1985-A）；给出 $\theta$ 族 $Z$ 容斥闭式（R1986-A）与首个非圈 $2$-连通族穷举门（$2322/2322$），以及甲切片的旁观圈因子化 $\Phi=QZ_{C_{b+c}}$（R1988-A，商系数全非负 $48/48$）；三承重恒等式经独立引擎复核（R1987-A）。
硬伤：① 仙人掌以外仍开——$\theta$ 乙切片（$g$ 不在对的路径）无因子化，只有门；② 甲切片的商 $Q$ 无一般闭式，目前只是逐例；③ 族门限于 $a,b,c\le5$（$\theta$）与 $n\le10$，无稠密/大参数对抗；④ “旁观圈因子化”只在一个族观察到，是否对一般 $2$-连通块成立未知，不能外推为结构定理；⑤ 割点分解要求 $v$ 割开 $(e,f)$ 与 $g$，若 $v$ 在 $g$ 内部（$g$ 跨块）不适用；⑥ 全弧未触及 ER 主问题的图上侧（$(U)$）。
升档路径：① 把甲切片商 $Q$ 的一般式先对 $b+c$ 固定、$a$ 变动拟合，再用 $Z_\Theta$ 容斥式证明整除与商非负；② 乙切片尝试以 $Z_{C_{a+b}}$ 或 $Z_{C_{a+c}}$ 为因子（对在的圈），检验是否有对称的因子化；③ 把“旁观部分整体因子化”抽象成 2-和/多重边锥语言，与 R1949-A/R1954-A 的 $\mathsf{MC}$ 归约对接。

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    assert t.count(ANCHOR12) == 1
    assert t.count('**R1988 对抗审查') == 0
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    old_stats = '文档统计：2390 行 / 614964 B。'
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
