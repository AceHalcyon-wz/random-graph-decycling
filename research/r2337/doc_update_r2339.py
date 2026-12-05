# -*- coding: utf-8 -*-
"""R2339-A documentation update: append the alpha-grid block before ## 6 and
replace the §0.0 state block in place."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2339-A（纯星系数的全 $\alpha$ 网格：$\vert U\vert\le2$ 的 $9/9$ 与三角形 $K_3$ 的 $27/27$ 全闭；新增切片 $(2,1),(1,2),(2,2)$ 与 $(2,1,1)$ 分别 $252/252/81/81$ 项、$\min 2/2/2/4$，$(2,2,1)$ 与 $(2,2,2)$ 恒零；独立引擎 $28/28$ 零失配。$P_4/K_{1,3}$ 的满支撑混合 $\alpha$ 与 $\vert U\vert=4$ 未测）。前序：R2338-A $(U)$ 窗口精确几何；R2337-A 独立重数 $\alpha\equiv1$。",
    "",
    r"结论：$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。R2339-A 把 R2337-A 的 $\alpha\equiv1$ 扩到 $\vert U\vert\le2$ 与 $K_3$ 的全 $\alpha$ 网格；$(U)$ 的窗口与斜率半边状态不变。",
    "",
    r"下一步：① $(U)$ 的 $A-H_q$ 显号平方积分恒等式；② $\vert U\vert=4$ 独立重数与 $P_4/K_{1,3}$ 满支撑混合 $\alpha$；③ GAP-2/GAP-4。",
]

RBODY = [
    r"**R2339-A（纯星系数的全 $\alpha$ 网格：$\vert U\vert\le2$ 与三角形全闭、$P_4/K_{1,3}$ 满支撑待测；PROVED-符号加独立门）**：探针头：$\mathcal G=[x^\alpha]T_{\rm c}\succeq0$（取自 §0.0 的 $\mathcal K$），对象 = 全 $\alpha\in\{0,1,2\}^{U}$ 的系数，量词 = 每拓扑、每 $\alpha$、每独立重数向量、每 $t$-次数，定义域 = 纯星图（三终端、终端权 $t$），状态 `PROVED`（所列网格）/`GAP`（$P_4$、$K_{1,3}$ 的满支撑混合 $\alpha$ 与 $\vert U\vert\ge4$）。",
    r"**(i) 结果（PROVED-符号计算）**：$\vert U\vert=1$：$\alpha=(1)$ 为 $63$ 项、$\alpha=(2)$ 为 $25$ 项，$\min$ 均 $2$。$\vert U\vert=2$（$P_3$）：$(1,1)$ 为 $679$ 项、$(2,1)$ 与 $(1,2)$ 各 $252$ 项、$(2,2)$ 为 $81$ 项，$\min$ 均 $2$；全正。三角形 $K_3$：$(1,1,1)$ 为 $354$ 项、$\min4$，$(2,1,1)$ 为 $81$ 项、$\min4$，均正；$(2,2,1)$ 与 $(2,2,2)$ 恒 $0$。",
    r"**(ii) 网格闭合（PROVED-归约）**：由 R2333-A(v) 的 $U$-展开，$\alpha_e=0$ 的边在两侧森林中都不出现，故 $[x^\alpha]T_{\rm c}$ 等于在子图 $U'=\{e:\alpha_e>0\}$ 上的同名系数；只需满支撑。$\vert U\vert=2$ 的 $3^2=9$ 个 $\alpha$ 由 (i) 的四个满支撑加归约全部覆盖。$K_3$ 的 $(2,2,1)$ 与 $(2,2,2)$ 恒零有结构原因：$S_2$ 已含两条（或三条）边，任一侧再加第三条必成圈，合法分裂为空；其余 $27$ 个 $\alpha$ 由降支撑归约或 $S_3$ 顶点置换（$K_3$ 的三个星同构，终端标号不参与）化到 $(1,1,1)$ 与 $(2,1,1)$。故 $K_3$ 的 $27$ 个 $\alpha$ 全闭。",
    r"**(iii) 未测（GAP）**：$P_4$ 与 $K_{1,3}$ 的满支撑混合 $\alpha$（支撑为全部 $3$ 条边且至少一个 $2$）未算；其非满支撑 $\alpha$ 已由 $\vert U\vert\le2$ 的网格覆盖。$\vert U\vert\ge4$ 未测。$\alpha\equiv1$ 的 $\vert U\vert\le3$ 见 R2337-A；本条不改变 $\mathcal K$ 的 `CONDITIONAL` 状态，也不构成 MTP$_{\rm star}$ 的一般证明。",
    r"**(iv) 独立门（COMPUTATIONALLY_VERIFIED）**：`research/r2337/verify_mixed.py` 用 `pure_star_mtp` 的全 $2^m$ 森林枚举在随机整重数 $0..2$ 上对撞 $7$ 个新切片（单边 $(2)$、$P_3$ 的 $(2,1)/(1,2)/(2,2)$、$K_3$ 的 $(2,1,1)/(2,2,1)/(2,2,2)$）：$7\times4=28/28$ 零失配（含两个恒零），口径仍为 $[x^\alpha]T_{\rm c}=\frac12\sum A$；落盘 `indep_mults_mixed.json` 与 `verify_mixed.json`。",
]


def build_rblock(dl, db):
    return RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)]


def assemble(old, dl, db):
    lines = old.split('\n')
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2338-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步（$(U)$ 侧，按序）')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + build_rblock(dl, db) + [''] + lines[j:]
    return '\n'.join(lines)


def main():
    old = io.open(DOC, encoding='utf-8', newline='').read()
    assert old.endswith('\n')
    n_old = old.count('\n')
    b_old = len(old.encode('utf-8'))
    dl = db = 0
    for _ in range(6):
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
    assert '最新 R = R2339-A' in new
    assert new.count('R2339-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2339_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2339'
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
