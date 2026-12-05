# -*- coding: utf-8 -*-
"""R2345-A documentation update: extended off-diagonal gate and the
disjoint-product bilinear correction."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2345-A（叶边非对角引理扩展门：$157$ 个随机森林（$n=3..7$、独立整重数 $0..2$）零负，`leaf_rand.json`；不相交并双线性恒等式：$B(X\otimes Y,X'\otimes Y')=g_2G_2B(X,X')+g_1G_1B(Y,Y')+\frac12{\rm corr}$，${\rm corr}$ 为 $26$ 项混合符号（$14$ 正、$12$ 负、$\min-\frac12$），故 $B$ 不可按连通分量因子化；交叉引理仍 `GAP`，$\mathcal K$ 仍 `CONDITIONAL`。）",
    "",
    r"结论：R2345-A 把 R2342-A(iii) 的非对角引理证据从五族（$n\le4$）扩到 $157$ 个随机森林（$n\le7$）；同时给出其按连通分量归纳的精确障碍（$26$ 项混合符号修正）。P1a 未达成。",
    "",
    r"下一步：① 用 $26$ 项修正检验连通分量归纳能否配平；② $M_{01}+M_{10}$ 的符号证书搜索；③ $(U)$ 侧不变（$A-H_q$ 恒等式）。",
]

RBODY = [
    r"**R2345-A（叶边非对角引理的扩展门与不相交并双线性修正；COMPUTATIONALLY_VERIFIED 加 PROVED 恒等式）**：探针头：$\mathcal G=\mathcal K$（取自 §0.0），对象 = $M_{01}+M_{10}$ 与 $B$ 在不相交并上的分解，量词 = 每森林（$n\le7$）、每标记顶点、每独立整重数、每 $A,B$，定义域 = 纯星图，状态 `COMPUTATIONALLY_VERIFIED`（扩展门）/`PROVED`（双线性恒等式）/`GAP`（非对角引理一般情形）。$\mathcal P_1$ = 修正项配平；$\mathcal P_2$ = 符号证书。",
    r"**(i) 扩展门（`COMPUTATIONALLY_VERIFIED`）**：`leaf_rand.py`（种子 $20261203$）在 $157$ 个随机森林上取 $n=3..7$、独立整重数 $0..2$、随机标记顶点 $w$ 与 $A,B\in\{0,1,2\}^3$，对 $M_{01}+M_{10}$ 逐 $t$-系数检查：零负、无最坏例；落盘 `leaf_rand.json`（`forest_cases 157, negative 0, worst null`）。这扩展 R2342-A(iii) 的五个基例族（单点、单边、$P_3$、$K_{1,3}$、$K_3$），但仍为有限抽样，不构成证明。",
    r"**(ii) 不相交并的双线性修正（`PROVED`，sympy 精确）**：对任意两个聚合 $X,Y$ 与 $X',Y'$（各自所在顶点集不相交）有 $B(X\otimes Y,X'\otimes Y')=g_2G_2B(X,X')+g_1G_1B(Y,Y')+\frac12{\rm corr}$，其中 ${\rm corr}$ 有 $26$ 个单项式、$14$ 个正系数与 $12$ 个负系数、$\min-\frac12$、$\max1$（`prod_bilinear.py`、`prod_bilinear.json`；符号按 $24$ 个分量变量计）。故 $B$ 在不相交并上不是可乘的，按连通分量逐块归纳会遇到这 $26$ 项跨分量耦合；这正是叶边非对角引理不能直接按分量拼接的精确原因。",
    r"**(iii) 状态与边界**：交叉引理（R2341-A）仍 `GAP`，与 $B_\Sigma\succeq0$、$\mathcal K$ 的等价性（R2342-A(i)）不变；R2344-A 的二分单调性反例与 R2345-A 的扩展门不矛盾——前者否定整层 $C(S)$ 的逐边单调，后者只验证单个 split 的对称化和 $M_{01}+M_{10}$。$\mathcal K$ 的 `CONDITIONAL` 状态不变。",
    "",
]


REVIEW = [
    r"R2345 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：非对角引理的扩展随机门与不相交并双线性修正，属有限证据加精确恒等式级增量；不含 P1a 定理，期刊档次不变。硬伤清单：① $157$ 个随机森林仍非全称，且重数只到 $2$；② ${\rm corr}$ 的 $26$ 项是精确的，但“为何恰好 $26$ 项、能否配平”未答；③ 不相交并修正只处理分量分解，不触及同一分量内部的抵消；④ 扩展门与 R2344-A 的单调性反例是不同对象，不能相互推出；⑤ 未落盘 `leaf_rand.py` 的运行日志，仅 JSON。升档路径：① 把 ${\rm corr}$ 按分量配对写成平方差；② 在 $M_{01}+M_{10}$ 上搜索显式有理证书（分母固定为 $2$）；③ 两轮无进展则按丙路径整理。改进以通过本审查为准。",
]


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2344-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步：')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)] + [''] + lines[j:]
    while lines and lines[-1] == '':
        lines.pop()
    lines = lines + [''] + REVIEW + ['']
    return '\n'.join(lines)


def main():
    old = io.open(DOC, encoding='utf-8', newline='').read()
    assert old.endswith('\n')
    n_old = old.count('\n')
    b_old = len(old.encode('utf-8'))
    dl = db = 0
    for _ in range(8):
        new = assemble(old, dl, db)
        ndl = new.count('\n') - n_old
        ndb = len(new.encode('utf-8')) - b_old
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    else:
        raise SystemExit('delta fixed point failed')
    assert new.count('|') == 0, 'pipe character'
    assert new.count('\r') == 0 and new.count('\t') == 0
    for k, line in enumerate(new.split('\n'), 1):
        if line.count('$') % 2:
            raise SystemExit('odd dollar at line %d' % k)
    assert '最新 R = R2345-A' in new
    assert new.count('R2345-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2345_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2345'
    with io.open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write(new)
    os.replace(tmp, DOC)
    print('backup', bak)
    print('lines %d -> %d (delta %+d)' % (n_old, n_old + dl, dl))
    print('bytes %d -> %d (delta %+d)' % (b_old, b_old + db, db))
    print('pipes', new.count('|'), 'cr', new.count('\r'),
          'tabs', new.count('\t'))


if __name__ == '__main__':
    main()
