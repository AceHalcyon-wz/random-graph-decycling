import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1957.md'

R1957 = r'''**R1957-A（多重边锥对的双线性门与本弧汇合归约）.**
门：多重边锥对（准边重数 $0$–$2$、$y$–终端重数 $1$–$2$、$1$–$3$ 个 $y$）上 $B(c(G{-}e),c(G/e))\succeq0$ $86/86$；与 R1954-A 的简单锥 $167/167$ 合读，双线性现象在加宽类上稳定。
汇合归约（本弧 R1938–R1956 的最终形态）：记 $\mathsf{MC}$ 为多重边锥类。
$$\text{全 VC-4 的 }(BL)\ \Longleftarrow\ \mathsf{MC}\text{ 的 }\Delta\succeq0\ \Longleftarrow\ \mathsf{MC}\text{ 对上的 }B\text{-引理}\ \big(B(M_Tv,v')\succeq0\big).$$
第一箭头为 R1949-A（终域邻接向上封闭 $+$ $z$-枢纽归约）；第二箭头为 R1954-A 的删–缩递推（三个非负项）与 R1956-A 的类内闭合。$B$-引理是全链唯一剩余缺口，且已在 $253$ 个锥对上零违例；它在五型非负锥上为假（R1954-A），必须用 R1953-A/R1956-A 的标记转移态证明。
限定：$\mathsf{MC}$ 的 $\Delta\succeq0$ 本身也是开问题，$B$-引理只是它的一个充分条件；两箭头均不涉及 ER 图（ER 无小覆盖），故本弧不直接推进 P1a 主链。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

REVIEW = r'''**R1957 对抗审查（R1938–R1956 弧：VC-3 闭环与 VC-4 归约链）.**
档次：VC-3 全族 $(BL)$ 与 $\Delta\succeq0$ 的无条件闭包（简单/多重图、$2$ 条独立证明）、叶剥离与块级扩域、$\Phi$ 加点单调性；VC-4 的“$z$-枢纽 $\to$ 多重边锥 $\to$ 删–缩递推”归约链与四条 no-go。作为“特殊类闭环 $+$ 归约”是扎实净增；对 P1a 主链（ER 图无小覆盖）无直接推进。
硬伤：① 所有结论限于覆盖 $3$（及归约后的多重边锥），与 ER 图距离不可压缩；② $B$-引理未证，且已证在非负锥上为假，须用标记转移态；③ $\mathsf{MC}$ 的 $\Delta\succeq0$ 与 VC-4 一般族仍开；④ 多处“先判假再修正”（R1950-A 逐型倾斜式、R1941-A 链式塌缩）说明本弧的代数直觉多次失效，写法上须以引擎对撞为第一原则（本轮已两次修订）。
升档路径：① 在 R1953-A 的 $22$ 态标记转移上把 $B$-引理写成“标记森林对的注入”，即负相关式组合证明的最小载体；② 检验 $\mathsf{MC}$ 的 $\Delta$ 是否关于准边重数单调（若单调，则 $m=0$ 的 VC-3 端点给出免 $B$ 的路线）；③ 用本弧的块级/叶剥离机器把 VC-3 闭环写成独立可发表单元。
'''

FRONTIER = ('最新 R = R1957-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 汇合归约：全 VC-4 的 $(BL)$ $\\Longleftarrow$ 多重边锥 $\\mathsf{MC}$ 的 $\\Delta\\succeq0$ $\\Longleftarrow$ $\\mathsf{MC}$ 对上的 $B$-引理（R1949-A/R1954-A/R1956-A/R1957-A）；$B$ 门累计 $253/253$，但在五型非负锥上为假（须用标记转移态证明）。'
            '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$合并投影分解 R1946-A）限定非归约路线的形态；跨度无低位塌缩（R1955-A）。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$；权威 $\\Delta$ 重核 $600/600$ 与 $2016/2016$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

ANCHOR_R = '## 6 严格下界机器'
ANCHOR_12 = '## 12 当前状态、依赖地图与下一步'


def assemble(text, dl, db, lines, nbytes):
    t = text.replace('@@DL@@', str(dl)).replace('@@DB@@', str(db))
    t = t.replace('@@LINES@@', str(lines)).replace('@@BYTES@@', str(nbytes))
    return t


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        text = f.read()
    assert '\r' not in text
    old_lines = text.count('\n') + 1
    old_bytes = len(text.encode('utf-8'))
    lines = text.split('\n')
    assert lines[6].startswith('最新 R = R1956-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    assert text.count(ANCHOR_12) == 1
    body = text.replace(ANCHOR_R, R1957 + '\n' + ANCHOR_R)
    body = body.replace(ANCHOR_12, REVIEW + '\n' + ANCHOR_12)
    assert body.count(old_frontier) == 1
    body = body.replace(old_frontier, FRONTIER)
    dl, db, nlines, nbytes = 0, 0, 0, 0
    for _ in range(60):
        cand = assemble(body, dl, db, nlines, nbytes)
        nl2 = cand.count('\n') + 1
        nb2 = len(cand.encode('utf-8'))
        if (dl, db, nlines, nbytes) == (nl2 - old_lines, nb2 - old_bytes, nl2, nb2):
            final = cand
            break
        dl, db, nlines, nbytes = nl2 - old_lines, nb2 - old_bytes, nl2, nb2
    else:
        raise RuntimeError('no fixed point')
    for ph in ('@@DL@@', '@@DB@@', '@@LINES@@', '@@BYTES@@'):
        assert ph not in final, ph
    assert final.count('\n') + 1 == nlines
    assert len(final.encode('utf-8')) == nbytes
    assert final.count('|') == text.count('|') == 0
    assert final.count('$$') % 2 == 0
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'), 'dollars', final.count('$$'))


if __name__ == '__main__':
    main()
