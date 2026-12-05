import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1918.md'

R1918 = r'''**R1918-A（VC-3 七计数全族的系数级 $(BL)$：$23/24$ 型、显式障碍与门）.**
框架：顶点覆盖 $\{u,v,w\}$、外侧独立，按邻域 $S\subseteq\{u,v,w\}$ 分七类计数 $n_S$，另记 $uw$ 边是否存在。转移 $c(H)=(\prod_S F_S)e_A$，$F_S=I+n_SY_S+\binom{n_S}2Y_S^2$，$Y_S=M_S/\lambda_S-I$。二阶截断是精确的：$\vert S\vert\le2$ 时 $Y_S^2=0$（成对合并算子的唯一非零非对角元是“未并 $\to$ 已并”），$Y_{\{u,v,w\}}^3=0$，且任意三因子乘积作用于初始向量为零。
核心规范化：把 $\lambda_S^{n_S}$ 换成形式符号并在 $M\equiv1$ 处取值，得
$$\Phi=\prod_S\lambda_S^{\,2n_S-K_S}\,B,\qquad K_S=4\ (S\ne S_*),\quad K_{S_*}=5,$$
$B\in\mathbb Z[n_S,t]$（$S_*$ 为被 $g$ 收缩的型）；该恒等式在三个随机计数向量上与直接 $\Phi$ 逐项相等。
结果：$24$ 个 $(x,S,uw)$ 型中 $23$ 型的 $B$ 系数全非负，故这 $23$ 型在 $\{n_S\ge2\ (S\ne S_*),\ n_{S_*}\ge3\}$ 上系数级 $(BL)$ 成立（$\lambda$ 幂与 $B$ 均全非负）；小计数角（非受约型 $\in\{0,1\}$、受约型 $\in\{1,2\}$）$256\times24=6144$ 例逐点精确核验零违例。其余混合档（部分型 $\ge2$、部分型 $\le1$）未覆盖，故这 $23$ 型记 `PROOF_CANDIDATE`。
第 $24$ 型（$x=v$、$S=\{u,v,w\}$、$uw\notin E$）：$B$ 含负系数（$K_c=3/4/5$ 分别为 $37/39/40$ 个负单项，起始项为 $n_vt^{26},n_vt^{27},n_vt^{28}$），故该型不存在“显号正性”规范化；$\Phi$ 本身在全部已测向量上仍系数非负——小计数角 $256$ 例、$n_{uvw}\le12$ 的 $315$ 例定向扫、$n_v\le50$ 的 $64$ 例压力扫。该型 `OPEN`，即 R1908-B 的负系数型，现精确定位到单项。
门：$K_{3,n}$ 特化在 $n=2..5$ 复现 R1908-A 闭式；七计数与四计数框架在 $6$ 个剖面逐项相等（后者经子集引擎 $6/6$ 验证）；落盘 `decycling_results/vc3_BL_formal.json`、`vc3_BL_small_window.json`、`vc3_BL_grid7.json`；脚本 `vc3_BL_full_sym.py`、`vc3_BL_formal.py`、`vc3_BL_small_window.py`、`vc3_BL_crosscheck.py`。
与旧结论的关系：把 R1908-B 的“一般 VC-3 的系数级 $(BL)$ 仍开”细化为“$23/24$ 型主体区已证、$1$ 型有显式负系数障碍”，并给出七计数框架的二阶截断判据；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1918-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；本弧把 VC-3 的系数级 $(BL)$ 推到七计数全族的 $23/24$ 型（主体区符号证明加小计数角 $6144$ 例门，`PROOF_CANDIDATE`），'
            '并定位唯一障碍型 $x=v,S=\\{u,v,w\\},uw\\notin E$ 的负系数（$n_vt^{26}$ 起），该型 `OPEN`。'
            '孪生族侧（R1917-A）已证两级塌缩：$\\Delta(K_{m,n})=(1+mt)^{2n-2m+4}Q_\\Delta$、$\\Phi=(1+mt)^{2n-2m+3}Q_\\Phi$ 对一切 $m\\ge3$；$(BL)$ 有闭式的族为 $K_{3,n}$..$K_{6,n}$。'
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
    assert lines[6].startswith('最新 R = R1917-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1918 + '\n' + INSERT_ANCHOR)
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
