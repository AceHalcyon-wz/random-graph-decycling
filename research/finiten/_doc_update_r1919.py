import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1919.md'

R1919 = r'''**R1919-A（任意环境下孪生类的 $\Delta$ 塌缩律；PROVED-机制加引擎门）.**
设 $H$ 含 $n$ 个孪生点 $b_1,\dots,b_n$（公共邻域 $S$，$s=\vert S\vert\ge2$），终端 $u,v,w\notin\{b_i\}$，$H$ 的其余部分任意（不要求顶点覆盖结构）。则 $c(H)$ 可写成 $v'M_S^{\,n}$（$v'$ 为 $H-\{b_i\}$ 的五型向量），$M_S=\lambda_SI+N_S$，$\lambda_S=1+st$，$N_S^{\,s}=0$（每步至少并两块 $S$-块）。于是
$$\Delta(H)=\sum_{i,j=0}^{s-1}\binom ni\binom nj\lambda_S^{\,2n-i-j}Q(N_S^iv',N_S^jv').$$
塌缩：$S\supseteq\{u,v,w\}$ 且 $s\ge3$ 时，最高层 $Q(N^{s-1}v')=Q(D)=0$、次高层 $\mathrm{polar}(N^{s-1}v',N^{s-2}v')=-A(N^{s-2}v')=0$（$\le2$ 块无 $A$ 分量），故 $\lambda_S^{\,2n-2s+4}\mid\Delta(H)$ 对任意环境 $H$ 成立。
$s=2$：$S=\{u,v\}$（或 $\{v,w\}$）时最高层 $Q(Nv')=Q(B)=0$，若再有 $b'+E=0$（$b',E$ 为 $v'$ 的分量；无 $u\sim w$ 或 $v\sim w$ 连接即满足）则 $\lambda_S^{\,2n}\mid\Delta$；$S=\{u,w\}$ 是唯一例外——最高层为 $E$ 型而 $Q(E)=E^2\ne0$，整除指数恰降为 $2n-2$。
门：$S=\{u,v,w\}$ 的 $n=2,3,4$（环境取 $z$ 连 $u$、又取 $z$ 连 $u,v,w$ 两种）整除 $(1+3t)^{2n-2}$ 余式全零；$S=\{u,w\}$ 的 $n=2,3,4$ 整除 $(1+2t)^{2n-2}$ 全零而不整除 $(1+2t)^{2n}$；$S=\{u,v\}$ 的 $n=2,3$ 整除 $(1+2t)^{2n}$ 全零。$K_{m,n}$ 特化回到 R1907-A/R1910-A 的指数 $2n-2m+4$。脚本：`logs/twin_general*.log` 的引擎核对（`type_engine.delta_poly`）。
与旧结论的关系：把 R1917-A 的指数律从完全二部族扩到“任意环境图中的终端覆盖孪生类”，并指出 $S=\{u,w\}$ 是唯一降一阶的终端配置；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1919-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；本弧把孪生塌缩律从 $K_{m,n}$ 扩到任意环境图的终端覆盖孪生类（$s\\ge3$：$\\lambda_S^{2n-2s+4}\\mid\\Delta$；$s=2$ 的 $\\{u,w\\}$ 是唯一降一阶配置），'
            '并在 $23/24$ 个 VC-3 型上给出系数级 $(BL)$ 的符号证明（$6144$ 例小计数角门），唯一障碍型为 $x=v,S=\\{u,v,w\\},uw\\notin E$。'
            '$(BL)$ 有闭式的孪生族为 $K_{3,n}$..$K_{6,n}$（R1917-B）。'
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
    assert lines[6].startswith('最新 R = R1918-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1919 + '\n' + INSERT_ANCHOR)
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
