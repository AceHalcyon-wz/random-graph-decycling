import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1940.md'

R1940 = r'''**R1940-A（VC-3 的 $(BL)$ 无条件闭合：单因子边差公式与 $\Delta$ 的边单调；PROVED$+$门）.**
传输复合：VC-3 图 $H$ 有 $c(H)=\prod_{z}M_{S_z}\,c(G_0)$（$z$ 遍历非终端点，$G_0$ 为终端三角形子图；与引擎逐型一致 $19/19$）。
单因子边差公式（$g=(t,z)$ 恰一个终端端点、$z$ 的邻域为 $S\ni t$，$P=c(H{-}z)$ 为任意五型向量；$12$ 种组合符号验证 $12/12$）：
- $\vert S\vert=1$：$\Delta(H)-\Delta(H{-}g)=t(t{+}2)\Delta(H{-}z)$；
- $S\in\{\{u,v\},\{v,w\}\}$：$=t(3t{+}2)\Delta(H{-}z)$；
- $S=\{u,w\}$：$=t(3t{+}2)\Delta(H{-}z)+A^2t^2(1{+}t)^2+2AE\,t^2(2t{+}1)$；
- $S=\{u,v,w\}$ 去 $u$ 或 $w$：$=t(5t{+}2)\Delta(H{-}z)+A^2t^2(1{+}t)^2+2AE\,t^2(3t{+}1)$；去 $v$：$=t(5t{+}2)\Delta(H{-}z)+2AE\,t^3$。
此处 $A=A(P)$、$E=E(P)$。由 R1939-A 的 $\Delta(H{-}z)\succeq0$ 与修正项的显式非负，得 $\Delta(H)\succeq\Delta(H{-}g)$ 对 VC-3 的一切终端--非终端边成立。
推论（VC-3 的 $(BL)$，无条件）：$\Phi(H,g)=\big[\Delta(H)-\Delta(H{-}g)+t^2\Delta(H/g)\big]/t$；两项系数级非负（$H/g$ 仍为 VC-3，R1939-A），且和被 $t$ 整除，故 $\Phi(H,g)\succeq_{\rm coeff}0$。这把 VC-3 的 $(BL)$ 由 R1931-A/R1933-A 的“归约（依赖增量不等式）”升为定理。
门：随机 VC-3 计数向量（$7$ 型、计数 $\le3$、含终端--终端基边）上边差非负 $149/149$、$\Phi$ 系数级非负 $149/149$（`research/finiten/vc3_bl_proof.py`）。
限定：$g$ 为终端--终端边的情形不在 $(BL)$ 的“$\le1$ 终端端点”假设内，未处理；多重边未纳入。与 R1939-A 合起来，VC-3 的 $\Delta$ 侧三件（正性、边单调、$(BL)$）全部无条件成立；VC-4 八 $T$-族仍只是归约。(@@DL@@ 行，@@DB@@ B)
'''

REVIEW = r'''**R1940 对抗审查（VC-3 的 $(BL)$ 闭环）.**
档次：$(BL)$ 是本项目主靶的等价瓶颈（R1861-A/R1906-A），此处首次在一个非平凡无限族（VC-3）上无条件、系数级闭合，机制（传输复合 $+$ 单因子边差 $+$ R1939 的余图正性）清楚可复用。
硬伤：① VC-3 类与 ER 主问题距离远（ER 图无固定三点覆盖），不能直接推进 P1a；② 终端--终端边与多重边未覆盖；③ 单因子公式依赖“非终端点只连终端”的结构，超出 VC-3 即失效（R1938-A 的 LP no-go 已把“一个非终端邻点”判为纯代数死路）；④ 边差公式中的修正项虽非负，但其与 $\Delta(H{-}z)$ 的比例系数 $t(3t{+}2),t(5t{+}2)$ 没有“最小性”论证（不排除更小系数）。
升档路径：① 把 VC-3 与割点乘性（R1878-A）、孪生塌缩（R1919-A/R1920-A）合并成“归约核 $\le3$”的完整类并做层账本；② 用同一传输语言处理 VC-4 的 $T$-族，检验单因子公式是否有 $15$ 态类比；③ 把单因子边差推广为“单点邻域 $+$ 一个非终端邻点”的传输差分，看能否绕过 LP no-go。
'''

FRONTIER = ('最新 R = R1940-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            '三连净增：终域星形加点引理（R1938-A）；VC-3 全族的无条件 $\\Delta\\succeq_{\\rm coeff}0$（R1939-A）与 VC-3 的 $(BL)$ 无条件闭合（R1940-A：单因子边差 $12/12$、边差门 $149/149$、$\\Phi$ 系数级门 $149/149$，不依赖增量不等式）。'
            '“一个非终端邻点”经 LP 判为纯代数 no-go（R1939-A），故星形路线的边界已确定。'
            'VC-4 八 $T$-族仍经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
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
    assert lines[6].startswith('最新 R = R1939-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    assert text.count(ANCHOR_12) == 1
    body = text.replace(ANCHOR_R, R1940 + '\n' + ANCHOR_R)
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
