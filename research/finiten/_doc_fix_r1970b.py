import io, shutil

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1970fixb.md'
HEAD = r'**R1970-A（$H_1$ 的加边近单调性 no-go'
ANCHOR = '## 6 严格下界机器'
STATS = '文档统计：2148 行 / 578761 B。'
OLD_SENT = r'$H_1$ 加边近单调 no-go（$2/208$ 微降）与 $(BL)_1$ 收缩主导（$266/266$ $S_1\ge H_1(H/g)$；R1970-A）；'
NEW_SENT = r'$H_1$ 加边单调门（引擎 $367/0$；撤回浮点假反例）与推论 $(BL)_1\Leftarrow[H_1$ 加边单调$]+[H_1\ge0]$（R1970-A 勘误）；'

BLOCK_TMPL = r'''**R1970-A（$H_1$ 的加边单调性：浮点假反例的撤回与引擎门 $367/0$；$(BL)_1$ 的充分条件；勘误）.**

撤回与勘误：先行探针用 numpy 整数除法（`t2/t1`，返回 float64）计算 $Q=\tau_2/\tau$，报"$H_1$ 加边 $2/208$ 微降"（降幅 $\sim10^{-14}$、分母 $2^{45}$）——这是浮点噪声，不是真值。用权威引擎 `type_engine.delta_poly` 直接读 $[t^{2n-5}]\Delta$ 复核争议实例得 $H_1(H)=H_1(H+g)=651$（精确整数相等）；$n=5..8$、$367$ 对随机 $(H,g)$（$g\notin E(H)$）与随机相邻终端对全部零下降。
结论（`CONJECTURAL`）：$H_1(H+g)\ge H_1(H)$ 对一切非桥边 $g$ 成立，门 $367/367$（`research/finiten/h1_mono_engine.py`）。
推论（条件定理）：若 $H_1$ 加边单调且 $H_1\ge0$（后者即 R1959-A 的电学 H1-DOM），则
$$S_1=H_1(H)-H_1(H-g)+H_1(H/g)\ \ge\ H_1(H/g)\ \ge\ 0,$$
即 $(BL)_1$ 成立。故 $(BL)$ 的第二壳归约为两条独立的电学正性：$H_1$ 的加边单调性与 $H_1\ge0$。
位置与局限：这是 $(BL)_1$ 的第一条非逐例路线；两条前提均未证。计算纪律：凡 $\tau_2/\tau$ 处必须用整数/`Fraction`（numpy 整数除法返回 float，D-121/D-140 类陷阱）。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''


def main():
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    # fixed point for the block's own annotation
    bl, bb = 0, 0
    for _ in range(30):
        blk = BLOCK_TMPL.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = BLOCK_TMPL.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk
    i = t.find(HEAD)
    assert i >= 0
    j = t.find(ANCHOR, i)
    assert j > i
    t = t[:i] + blk + t[j:]
    assert t.count(STATS) == 1
    t = t.replace(STATS, '文档统计：@@L@@ 行 / @@B@@ B。')
    assert t.count(OLD_SENT) == 1
    t = t.replace(OLD_SENT, NEW_SENT)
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
    print('block annotation', bl, bb)


if __name__ == '__main__':
    main()
