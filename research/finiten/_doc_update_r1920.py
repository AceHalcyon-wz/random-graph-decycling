import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1920.md'

R1920 = r'''**R1920-A（$\Phi$ 侧孪生塌缩律；PROVED-机制加引擎门）.**
与 R1919-A 同设定（$n$ 个孪生点、公共邻域 $S$、终端 $u,v,w\notin\{b_i\}$、其余部分任意）。按 $g$ 是否触碰孪生类两分：
(i) $g$ 不与任何孪生点相交：$c(H)=v'M_S^{\,n}$、$c(H/g)=v''M_S^{\,n}$，故
$$\Phi=\sum_{i,j=0}^{s-1}\binom ni\binom nj\lambda_S^{\,2n-i-j}B(N_S^{\,i}v',N_S^{\,j}v''),$$
最高层 $B(D,D)=0$、次高层 $-A(N^{s-2}v'')-A(N^{s-2}v')=0$（$\le2$ 块无 $A$ 分量），故 $\lambda_S^{\,2n-2s+4}\mid\Phi$（$S\supseteq\{u,v,w\}$、$s\ge3$）；
(ii) $g=(x,b)$ 收缩一个孪生点：$c(H/g)=v''M_S^{\,n-1}$，同法给 $\lambda_S^{\,2n-2s+3}\mid\Phi$。
$s=2$ 的对应：$S=\{u,v\}$（或 $\{v,w\}$）且 $g$ 不相交时 $\lambda_S^{\,2n}\mid\Phi$；$S=\{u,w\}$ 因最高层为 $E$ 型（$B(E,E)=Q(E)=E^2\ne0$）指数降一，$g$ 不相交由 $2n-2$、$g$ 收缩孪生点由 $2n-3$。
门：六组逐一引擎整除余式零点——$\{u,v,w\}$ 不相交（$n=2,3,4$，$(1+3t)^{2n-2}$）与收缩（$n=2,3$，$(1+3t)^{2n-3}$）、$\{u,v\}$ 不相交（$n=2,3$，$(1+2t)^{2n}$）、$\{u,w\}$ 不相交（$n=2,3$，$(1+2t)^{2n-2}$）与收缩（$n=2,3$，$(1+2t)^{2n-3}$）；$K_{m,n}$ 特化回到 R1917-A 的 $\lambda^{2n-2m+3}$。脚本：`logs/twin_phi.log`、`logs/twin_phi2.log`（`type_engine.polar5`）。
与旧结论的关系：R1917-A 的 $\Phi$ 指数律由 $K_{m,n}$ 扩到任意环境图的终端覆盖孪生类，并把“$g$ 是否触碰孪生类”识别为指数差一的唯一来源；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1920-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；孪生侧两律已闭：$\\Delta$ 与 $\\Phi$ 在任意环境图的终端覆盖孪生类上分别有塌缩指数 $2n-2s+4$（$g$ 不触碰孪生类）与 $2n-2s+3$（$g$ 收缩孪生点），$S=\\{u,w\\}$ 为唯一降一阶配置（R1919-A、R1920-A）；'
            'VC-3 系数级 $(BL)$ 为 $23/24$ 型（R1918-A），唯一障碍型 $x=v,S=\\{u,v,w\\},uw\\notin E$；$(BL)$ 闭式族为 $K_{3,n}$..$K_{6,n}$。'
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
    assert lines[6].startswith('最新 R = R1919-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1920 + '\n' + INSERT_ANCHOR)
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
