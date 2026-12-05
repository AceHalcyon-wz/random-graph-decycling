import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1958.md'

R1958 = r'''**R1958-A（缩边终端 labeling 引理：锥类 $(BL)$ 的一处假警报与修正门；PROVED-引理加门）.**
引理：设边 $g$ 恰有一个终端端点 $u$，$u^*$ 为其在 $G/g$ 中的像。对含 $g$ 的森林 $F$，$u,v,w$ 的连通划分在收缩下不变（$g$ 只把 $u$ 挪到 $u^*$，不改变任何两终端是否同块），故 $c(G/g)$ 必须按像三元组 $(u^*,v,w)$ 计算；若按 $G/g$ 的任意重标号把终端当作 $(v,w,u^*)$，所得向量不同，且 $Q$ 只在 $u\leftrightarrow w$ 下对称（R1862-A 的例外对现象），由此算出的 $\Phi$ 可出现假负系数。
假警报与勘误：对 VC-4 锥（终端 $0,1,2$、准顶点 $z=3$、$y$ 接 $T\subseteq\{u,v,w\}$）的辐条 $z$–$u$ 用重标号探针曾报 y–终端边 $B<0$ $12/200$、$\Phi<0$ $3/200$；实例 $T=[(2,),(1,2),(1,)]$、$g=(3,0)$、$n=7$ 给伪值 $[0,0,1,19,153,684,1843,2996,2711,1035,-22]$（$t^{10}$ 系数 $-22$）。修正后 $c(G/g)$ 的 $B,B'$ 分量互换（$Q$ 不变），$\Phi=[0,1,19,155,718,2084,3905,4630,3180,968]\succeq0$；故该负值是 labeling 错误，不是 $(BL)$ 反例。
修正门（系数级）：(i) 简单锥的全部 $1728$ 条“至多一个终端端点”的边：$\Phi\succeq0$ $1728/1728$，且逐型删–缩 $c(G)=c(G-g)+t\,c(G/g)$ 与三图恒等式 $t\Phi=\Delta(G)-\Delta(G-g)+t^2\Delta(G/g)$ 同为 $1728/1728$；(ii) 多重边锥（R1956-A 类：准边重数 $1$–$2$、$y$–终端重数 $1$–$2$、$1$–$3$ 个 $y$、$m\le13$）：$1130$ 条同类边，$\Phi\succeq0$ $1130/1130$，两恒等式同为 $1130/1130$（`research/finiten/cone_BL_correct_labels.py`）。
影响面：$B$-引理的两个门（R1954-A 的 $167/167$、R1957-A 的 $86/86$）只取准边 $e=z$–$y$（两端皆非终端），收缩不换标号，不受影响；权威引擎 `type_engine.check_instance` 一直按 $T[u],T[v],T[w]$ 取像三元组，历史 $(BL)$ 门 $1089$ 例同样不受影响。
位置：把 $(BL)$ 的系数级证据从随机图/具名族/$K_{m,n}$/VC-3/$T$-族扩到锥与多重边锥两类；R1957-A 的汇合归约与 $B$-引理缺口判定不变。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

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
    assert lines[6].startswith('最新 R = R1957-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1958 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1957-A', '最新 R = R1958-A')
    stats_old = '文档统计：2039 行 / 555045 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '（简单锥 $1728/1728$ 边与多重边锥 $1130/1130$ 边的 $(BL)$ 门；另修正一处缩边终端 labeling 假警报，R1958-A）'
    anchor2 = '三条 no-go'
    assert frontier.count(anchor2) == 1
    frontier = frontier.replace(anchor2, ins + anchor2)
    body = body.replace(old_frontier, frontier)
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
    assert final.count('$$') % 2 == 0
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'))


if __name__ == '__main__':
    main()
