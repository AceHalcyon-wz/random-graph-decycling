import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1921.md'

R1921 = r'''**R1921-A（例外型 $(c,d)$ 切片的 $(BL)$ 闭式与凸性证明；PROVED）**
设 $H$ 由终端 $u,v,w$、$c$ 个 $\{u,w\}$-型顶点与 $d$ 个 $\{u,v,w\}$-型顶点组成（$uw\notin E$），$g=(v,b)$ 取一个全邻域顶点。则
$$\Phi=2t^2(1+2t)^{2c-2}(1+3t)^{2d-3}\big(Ac^2+Bc+C\big),$$
$$A=t^2(3t+1)^2,\quad B=d(12t^4+10t^3+2t^2)-6t^4+13t^3+20t^2+8t+1,\quad C=(d-1)(dt^2+2t+1)(1+2t)^2.$$
证明（凸性 + 端点）：$A\succeq0$；$2A+B=(12d+12)t^4+(10d+25)t^3+(2d+22)t^2+8t+1\succeq0$；$A+B+C=(4d^2+8d+3)t^4+(4d^2+14d+11)t^3+(d^2+13d+9)t^2+(6d+2)t+d\succeq0$。逐 $t$-系数看，$Ac^2+Bc+C$ 是 $c$ 的凸二次式，其在 $c\ge1$ 上的导数 $2Ac+B\succeq2A+B\succeq0$，故 $Ac^2+Bc+C\succeq A+B+C\succeq0$。$c=0$ 时 $C\succeq0$（$d\ge1$）；$d=1$ 时 $B'$ 被 $(1+3t)$ 整除且 $B'/(1+3t)=c\big(ct^2(1+3t)+2t^3+7t^2+5t+1\big)\succeq0$。故 $\Phi\succeq_{\rm coeff}0$ 对该切片的一切 $c\ge0$、$d\ge1$ 成立。
门：符号式与子集枚举引擎逐系数相等 $8/8$：$(c,d)=(0,2),(0,3),(1,2),(1,3),(2,2),(2,3),(2,4),(3,3)$；$c=0$ 退化为 R1908-A 的 $2t^2(d-1)(1+3t)^{2d-3}(dt^2+2t+1)$；判别式 $4AC-B^2$ 在 $(d,t)$ 中有 $14$ 个负系数（$d=0,1,2$ 三档同），故“二次式整体配平方”路线在此族不成立，凸性端点论证是唯一可用形态。脚本与日志：`logs/vc3_exc_cd.log`、`logs/vc3_cd_quad.log`、`logs/vc3_cd_gate.log`。
与旧结论的关系：把 R1918-A 的唯一障碍型在一个两参数切片上完全闭合（系数级 $(BL)$），并给出“凸二次 + 导数非负 + 端点非负”的证明范式；含 $\{u,v\}$、$\{v,w\}$ 型的全 $(a,b,c,d)$ 族其 $\lambda$-结构不同（$a,b$ 出现后 $\Phi/(1+2t)^{2(a+b+c)}$ 不是多项式），仍待定；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1921-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-3 系数级 $(BL)$ 现为：$23/24$ 型的主体区（R1918-A）加唯一障碍型的 $(c,d)$ 切片全闭（R1921-A，$c\\ge0,d\\ge1$）；'
            '孪生侧两律已闭（R1919-A、R1920-A）。$(BL)$ 闭式族 $K_{3,n}$..$K_{6,n}$。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80$ 例，代数门 $392/392$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

INSERT_ANCHOR = '## 6 严格下界机器'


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
    assert lines[6].startswith('最新 R = R1920-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1921 + '\n' + INSERT_ANCHOR)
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
    assert final.count('|') == text.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'))


if __name__ == '__main__':
    main()
