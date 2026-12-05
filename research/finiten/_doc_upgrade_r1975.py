import io, shutil

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1975up.md'
HEAD = r'**R1975-A（顶壳整数化与"无终端端点加边"的 $H_0$ 单调性；PROVED）.**'
ANCHOR = '## 6 严格下界机器'

NEW_BLOCK = r'''**R1975-A（顶壳整数化、删–缩与 $H_0$ 加边单调性：对一切边 $g$ 成立；PROVED）.**

整数化：$H_0(X)=\tfrac14N(X)^2$，其中 $N(X)=F_{uv}+F_{vw}-F_{uw}$、$F_{xy}=\det L_X[V\setminus\{x,y\}]$（分离 $x,y$ 的 $2$-森林数，整数）；等价地 $N=2\tau(X)u_e(f)$（转移电流定理）。
删–缩（对一切边 $g$）：含 $g$ 的分离 $2$-森林 $F$ 中 $g$ 的两端本在同一分量，故收缩 $g$ 后分量结构不变、任意顶点对的分离性不变；不含 $g$ 者即 $X$ 的 $2$-森林。于是 $F_{xy}(X+g)=F_{xy}(X)+F_{x^*y^*}(X/g)$（$x^*,y^*$ 为像点），三对相加得
$$N(X+g)=N(X)+N(X/g).$$
推论（对一切边 $g$，含"$g$ 接终端"与"$g$ 接两个终端"的情形）：记 $a=N(X)\ge0$、$b=N(X/g)\ge0$，则
$$H_0(X+g)-H_0(X)=\tfrac14\big[(a+b)^2-a^2\big]\ \ge\ 0,\qquad S_0=\tfrac12N(X+g)\,N(X/g)\ \ge\ 0 .$$
$N\ge0$ 由转移电流非负（有效电阻三角不等式 $R_{uw}\le R_{uv}+R_{vw}$）。
门：$g$ 避开终端 $37$ 例、$g$ 恰一个终端端点 $68$ 例，三图恒等式 $4H_0=N^2$、$N$ 删–缩、$S_0=\tfrac12N(X{+}g)N(X/g)$ 与 $H_0$ 单调性全部精确成立；另 $120$ 例 $N$ 加边零下降。
意义：$k=0$ 的 `SM` 与 $(BL)_0$ 由同一整数恒等式一并给出（后者亦见 R1857-A），顶壳不再依赖 Schur 余的间接论证。
局限：$k\ge1$ 无同类整数化（$H_1$ 非平方）；`SM` 的 $k\ge1$ 仍 `CONJECTURAL`。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

OLD_REVIEW_HARD = r'''硬伤：① 只覆盖$g$ 无终端端点，而 $(BL)$ 归纳需要"至多一个终端端点"的全部情形；'''
NEW_REVIEW_HARD = r'''硬伤：① 初稿只覆盖 $g$ 无终端端点（该限制已由 R1975-A 修订版取消：含 $g$ 的分离 $2$-森林收缩不改变分量结构，故删–缩对一切 $g$ 成立）；'''


def main():
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    bl = bb = 0
    for _ in range(30):
        blk = NEW_BLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = NEW_BLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk
    i = t.find(HEAD)
    assert i >= 0
    j = t.find(ANCHOR, i)
    assert j > i
    t = t[:i] + blk + t[j:]
    assert t.count(OLD_REVIEW_HARD) == 1
    t = t.replace(OLD_REVIEW_HARD, NEW_REVIEW_HARD)
    stats_old = '文档统计：2194 行 / 585851 B。'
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
