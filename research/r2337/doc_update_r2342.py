# -*- coding: utf-8 -*-
"""R2342-A documentation update: record the equivalence of the cross lemma
with Bcal-positivity, the randomized counterexample search, and the
off-diagonal leaf lemma."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2342-A（交叉引理与 $B_\Sigma\succeq0$ 的等价：${\rm Cross}(U,e)=\frac12[z_e]B_\Sigma(U)$，故 R2341-A 的交叉引理不是更弱目标，而是同一命题在单条边上的投影；随机反例搜索 $120$ 图、$400$ 条边（独立整重数 $0..2$）零负；叶边二乘二非对角引理 $M_{01}+M_{10}\succeq0$ 在单点/单边/$P_3$/$K_{1,3}$/$K_3$ 五族上验证，森林情形的叶边交叉条件性闭合；$P_4$ 独立重数交叉门超时无结论；$\mathcal K$ 仍 `CONDITIONAL`。）",
    "",
    r"结论：R2342-A 修正 R2341-A 的读法——交叉引理与 $B_\Sigma\succeq0$ 等价，不降低逻辑强度；新增随机搜索零负与叶边非对角引理的有限验证，P1a 未达成。",
    "",
    r"下一步：① 证 $M_{01}+M_{10}\succeq0$ 的一般情形；② 含圈边的三态双通道；③ $(U)$ 侧不变。",
]

RBODY = [
    r"**R2342-A（交叉引理的等价形式、随机反例搜索与叶边非对角引理；等价 `PROVED`，非对角 `COMPUTATIONALLY_VERIFIED`）**：探针头：$\mathcal G=\mathcal K$（取自 §0.0），对象 = ${\rm Cross}(U,e)$ 与 $B_\Sigma(U)$ 的 $z_e$-分层，量词 = 每个简单 $U$、每条边 $e$、每独立重数向量，定义域 = 纯星图，状态 `PROVED`（等价）/`COMPUTATIONALLY_VERIFIED`（非对角有限实例）/`GAP`（非对角一般情形）。$\mathcal P_1$ = 非对角引理；$\mathcal P_2$ = 含圈边的双通道。",
    r"**(i) 等价（`PROVED`）**：由 $B_\Sigma(U)=B_\Sigma(U-e)+2z_e{\rm Cross}(U,e)+z_e^2B_\Sigma(U/e)$（R2341-A(ii)）直接读出 ${\rm Cross}(U,e)=\frac12[z_e]B_\Sigma(U)$，右边是其余 $z$-变量与 $m,t$ 的多项式。故“交叉引理对一切 $U,e$”与“$B_\Sigma(U)\succeq0$ 对一切 $U$”等价，进而与 R2337-A 的 MTP$_{\rm star}$、$\mathcal K$ 等价。R2341-A(iii) 的“若…则…”应读作等价改写，不是更强的充分条件；交叉引理的价值在形状（单个双线性式、可归纳），不在逻辑强度。数值核对：$P_3$ 上取随机整重数，$[z_0]B_\Sigma-2{\rm Cross}(U,e_0)=0$、$[z_0^2]B_\Sigma-Q(V_{U/e})=0$、$[z_0^0]B_\Sigma-Q(V_{U-e})=0$ 三项全零。",
    r"**(ii) 随机反例搜索（`COMPUTATIONALLY_VERIFIED`）**：`cross_random.py` 在 $120$ 个随机简单图（$n=3..6$、$m=1..7$）上取独立整重数 $0..2$，对每条边算 ${\rm Cross}(U,e)$ 的 $t$-多项式并逐系数检查，同时对 $B_\Sigma(U)$ 逐系数检查：$400$ 条边与 $120$ 个 $B_\Sigma$ 全部零负；落盘 `cross_random.json`（`cases 120, edge_checks 400, bcal_neg 0, cross_neg 0`）。这是随机抽样门，不是全称证明。",
    r"**(iii) 叶边四分解与非对角引理（`PROOF_CANDIDATE` 条件性）**：设 $e$ 为叶子边、$W$ 为去叶后图的森林和、$A$ 为叶重数、$B$ 为新增外部星，置 $X={\rm star}(A)\otimes W$、$Y=W^{+A}$，则 ${\rm Cross}(U,e)$ 在 $z_B$ 上展开为 $M_{00}+z_B(M_{01}+M_{10})+z_B^2M_{11}$，其中 $M_{00}=B({\rm star}(B)\otimes X,{\rm star}(B)\otimes Y)$、$M_{11}=B(X^{+B},Y^{+B})$、$M_{01}=B({\rm star}(B)\otimes X,Y^{+B})$、$M_{10}=B(X^{+B},{\rm star}(B)\otimes Y)$。由 R2341-A(ii) 的共轭恒等式，$M_{00}\succeq0$ 与 $M_{11}\succeq0$ 分别由更小图的叶边交叉归纳得到（基例：单点图 $B({\rm star}(A)\otimes{\rm star}(N),{\rm star}(N+A))\succeq0$，$63$ 项全非负）。非对角引理 $M_{01}+M_{10}\succeq0$ 已在单点、单边、$P_3$、$K_{1,3}$、$K_3$ 五族各 $6$ 轮随机整重数上逐系数验证（$\min$ 取 $1/4..32$，负系数 $0$；`leaf_test.py`、`leaf_test.json`）。若该引理对一切 $W$ 成立，则对一切森林 $U$ 与一切边 $e$ 有 ${\rm Cross}(U,e)\succeq0$，从而 $B_\Sigma(U)\succeq0$ 对一切森林 $U$；含圈 $U$ 尚缺含圈边的同类引理。",
    r"**(iv) 计算上限与风险**：$P_4$ 的独立重数交叉门（`cross_indep.py P3`）在 $590$ 秒内未输出首条边结果，退出码 $124$，记为计算上限、不作结论；R2341-A 的 $P_3$ 双边共享重数与 $K_3$ 独立重数结果不变。非对角引理目前只是有限验证；不得把它写成已证。$\mathcal K$ 的 `CONDITIONAL` 状态不变。",
    "",
]


REVIEW = [
    r"R2342 弧审稿结论（顶刊审稿人对抗审查，增量）。档次：等价性修正、随机反例门与叶边非对角引理的有限验证，属路线坐标的精确化与有限证据增量；不含 P1a 定理，期刊档次不变。硬伤清单：① “交叉引理等价于 $B_\Sigma\succeq0$”是代数恒等式的直接推论，不得据此宣称路线变易；② 随机搜索只是 $120$ 图的抽样，不得写成全称；③ 非对角引理只在五族各 $6$ 轮整重数上验证，一般 $W$ 与独立符号重数未测；④ 叶边归纳的 $M_{00}$、$M_{11}$ 依赖“更小图”的交叉，归纳只对森林闭合，含圈图未覆盖；⑤ $P_4$ 独立重数超时，未得结论。升档路径：① 用 ${\rm star}$-共轭恒等式把 $M_{01}+M_{10}$ 化为含 $W$ 的单式并证明；② 对含圈边构造三态（删/留/缩）双指标对象 $V_{U/S,-T}$ 的同类二乘二引理；③ 若两轮无实质推进，按丙路径整理森林情形与已证族。改进以通过本审查为准。",
]


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2341-A')]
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
    assert '最新 R = R2342-A' in new
    assert new.count('R2342-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2342_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2342'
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
