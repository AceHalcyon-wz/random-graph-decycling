import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2060.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2060-A（XB 的等价形式：$T$ 在"删边 + 收缩边"下超可加；R2057–R2060 弧审稿入 $\S11.6$）.**
(i) 等价（`PROVED`）：由 R2059-A(i) 的恒等式 $T(H)=T(H-e)+t_e^{2}T(H/e)+t_e\mathrm{CROSS}_0(H,e)$ 与 $t_e$ 为单项，得
$$\mathrm{CROSS}_0(H,e)\succeq0\iff T(H)\succeq T(H-e)+t_e^{2}\,T(H/e).$$
故统一纸面口可读作：**$T$ 对"删边 $+$ 收缩边"超可加**（对一切不把三点中两点合并的边）。
(ii) 现状：超可加形式在已检实例上全部成立——数值门 $137$ 例、符号核验 $C_5$–$C_8$ 与 $K_{3,3}$（R2054-A、R2055-A）、臂型边恒等式门 $3$ 例（R2059-A）。
(iii) 归约总账（最终形态）：$\mathrm{MTP}\iff T\succeq0$；$T\succeq0$ 由"$uw$-叶族（已证：$\Phi=B_{uw}Z_{uw}$ 等四类）+ 剥叶 + 边消去 + 超可加（$=$ XB）"生成；即
$$\mathrm{MTP}\ \Longleftarrow\ \big[\text{四类 }uw\text{-侧（已证）}\big]+\big[\text{$T$ 的超可加性}\big].$$
状态：(i) 等价；(ii) 门账；(iii) 最终归约账；超可加性仍 `OPEN`（唯一纸面口）；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2057–R2060 弧审稿结论（两纸面口合一与超可加读法）.**
档次：把混合 $\Phi$ 的独立纸面口并入 XB，并把 XB 改写为"$T$ 的超可加性"——纸面口由两条降为一条，且形态是"删边/收缩"归纳的标准形状。
硬伤清单：(1) 超可加性未证；(2) 臂型边只有恒等式与符号核验，无数值门；(3) "$T\succeq0$ 于收缩图"须与超可加同步归纳才有意义。
升档路径：(a) 逐边归纳：森林上 $T\equiv0$（R2039-A）为基态，若超可加性成立则 $T\succeq0$ 沿"删边/收缩"归纳到底；(b) 把 $\mathrm{CROSS}_0$ 的极化形式配对成平方和（与主靶"平方和形态"一致）。

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    bl = bb = 0
    for _ in range(30):
        blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk and '|' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R2059-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    pos = t.find('\n## 12 ')
    assert pos > 0 and t.count('\n## 12 ') == 1
    t = t[:pos + 1] + REVIEW + t[pos + 1:]
    frontier = old_frontier.replace('最新 R = R2059-A', '最新 R = R2060-A')
    ins_old = '两纸面口合一（R2059-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '超可加读法 $\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；')
    stats_old = '文档统计：3187 行 / 751223 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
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
    assert '\r' not in t
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('WRITTEN %d -> %d (+%d), %d -> %d (+%d)' % (old_lines, L, L - old_lines, old_bytes, B, B - old_bytes))
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2060-A'))


if __name__ == '__main__':
    main()
