import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1941.md'

R1941 = r'''**R1941-A（链式复合不塌缩：$2$-链塌缩律的反例、叶边律与路径律的否证；no-go）.**
诱人猜想（本轮被否）：设 $y$ 只邻接终端集 $S_y$，$x$ 邻接 $y\cup T_x$，则 $c(G{+}x)=\big[(1{+}t)M_3(T_x)M_3(S_y)\big]c(G)$，从而 $\Delta(G{+}x)=(1{+}t)^2\Delta(G{+}x_{\text{无边}})$（“非终端边各付 $(1{+}t)^2$”）。
正确算子：把新顶点并入分区的扩展算子 $E^{(3)}_S:\mathrm{Bell}(3)\to\mathrm{Bell}(4)$（$T\subseteq S$ 独立时把 $T$ 各块并一、把新标号放入该块，权 $t^{\vert T\vert}$；$T=\varnothing$ 时新标号自成一块）。复合为 $\pi\,M^{(4)}_{T_x\cup\{y\}}\,E^{(3)}_{S_y}$。
判决：该复合等于 $(1{+}t)M_3(T_x)M_3(S_y)$ 只在 $15/64$ 个 $(S_y,T_x)$ 对上成立，其余 $49/64$ 含从 $t^3$ 起的修正（如 $S_y=T_x=\{u\}$ 时对角多出 $-t^3$）。
具体反例（$n=5$，边 $(01),(02),(12),(14),(24),(23),(34)$，终端 $012$；$y=4$ 邻 $\{1,2\}$，$x=3$ 邻 $\{2,4\}$）：引擎给 $\Delta=t(1{+}t)(1{+}4t{+}5t^2)^2$；删边 $(34)$ 后 $\Delta=t(1{+}t)^3(2t{+}1)^2$，$(1{+}t)^2$ 倍为 $t(1{+}t)^5(2t{+}1)^2$，相差 $-4t^4(1{+}t)(t^3{+}5t^2{+}4t{+}1)\ne0$。
连带否证：一般叶边律 $\Delta(H)=(1{+}t)^2\Delta(H{-}xy)$（$x$ 只有一个非终端邻点 $y$）随机测试 $306$ 例失败 $211$；非终端部分为路径时的整族缩放律随机测试 $300$ 例失败 $199$。
后果（边界的钉死）：星形路线的可证域恰为“新点只邻接终端核”（R1938-A/R1939-A/R1940-A），任何非终端邻接即破坏缩放；而 $15$ 态 LP no-go（R1939-A）已排除“比例于 $\Delta$ 的项加非负余项”的一切代数分解。故 $\Delta\succeq0$ 向一般图的推进不能来自本族代数分解。
方法学（D 系列新条目）：把扩展算子误写成“嵌入” lift（$5\to15$ 只添加单点标号、不合并 $y$ 所在块）会伪造出塌缩恒等式（本轮草稿曾得 $64/64$ 与 $512/512$ 的假读数）；一切复合读数必须与引擎逐型对撞后才可引用。R1938-A 的 $15$ 态引理本身未受影响（其对撞用的是引擎暴力 $v_{15}$）。
主靶不变；本条为负结果，登记以封闭“链式/森林诱导”路线。(@@DL@@ 行，@@DB@@ B)
'''

REVIEW = r'''**R1941 对抗审查（负结果的证伪力）.**
档次：负结果，但证伪方式干净（具体反例 $+$ 算子层面的 $49/64$ 修正结构），并钉死了星形路线的可证边界；对后续选题有直接的排雷价值。
硬伤：① 反例为单点，未刻画“修正项”的一般形态；② 叶边律/路径律的否证是随机样本（虽量大），非穷举；③ “可证域恰为终端核邻接”的表述依赖 R1939-A 的 LP no-go，而该 no-go 只覆盖“比例项 $+$ 非负余项”的分解形态。
升档路径：① 把 $2$-链修正项的一般形态写出（它仍是 $\Delta$ 的二次泛函，可能给出新的归纳不变量）；② 在 $15$ 态锥上寻找非“比例 $+$ 非负”的分解（如允许两项 $\Delta$ 投影）；③ 把负结果转成正结果：对“修正项可被其余非负项吸收”的子类做分类。
'''

FRONTIER = ('最新 R = R1941-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            '正结果三连：终域星形加点引理（R1938-A）、VC-3 全族无条件 $\\Delta\\succeq_{\\rm coeff}0$（R1939-A）、VC-3 的 $(BL)$ 无条件闭合（R1940-A，单因子边差 $12/12$、门 $149/149$ 各两处）。'
            '边界已钉死：“一个非终端邻点”经 LP 判为纯代数 no-go（R1939-A），且链式复合不塌缩（R1941-A：$2$-链只在 $15/64$ 成立、$49/64$ 含 $t^3$ 起修正；叶边律 $211/306$ 失败、路径律 $199/300$ 失败）——星形路线的可证域恰为“新点只邻接终端核”。'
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
    assert lines[6].startswith('最新 R = R1940-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    assert text.count(ANCHOR_12) == 1
    body = text.replace(ANCHOR_R, R1941 + '\n' + ANCHOR_R)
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
