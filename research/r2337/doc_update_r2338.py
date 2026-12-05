# -*- coding: utf-8 -*-
"""R2338-A documentation update (separate round after R2337-A):
- append R2338-A before ## 6;
- replace §0.0 block in place;
- fix the denominator sign in the §6.4 window formula (line containing
  '无条件窗口：');
- append D-373 to §11.2 before the §11.3 heading.
Atomic binary-safe write with fixed-point (delta) line."""
import io
import os
import shutil
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DOC = os.path.join(ROOT, '随机图去环数.md')

NEW0 = [
    r"最新 R = R2338-A（$(U)$ 窗口函数 $A(\kappa)$ 的精确二阶几何：$A''=-1/(1-\kappa)-c<0$、严格凹、唯一最大值 $\kappa^*=1-W(e^{c-1})/c$；窗口根的严格夹逼 $(0.006367667,0.006372765]$（$c=3$）与 $(0.014664646,0.014709817]$（$c=4$）等五组，精确根 $0.006367731/0.014665456/0.022753805/0.020041278/0.024434503$；D-373 修正 R2335-A(iii) 的 $A''$ 符号与凸侧判读）。前序：R2337-A 独立重数纯星系数正性 $\vert U\vert\le3$。",
    "",
    r"结论：$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。$(U)$ 的窗口宽度与 $A$ 的几何现钉死到 $O(10^{-5})$，但 $(U)$ 的平方积分义务与斜率半边仍未证；$(L)$ 的独立重数正性只到 $\vert U\vert\le3$。",
    "",
    r"下一步（$(U)$ 侧，按序）：① $A-H_q$ 的显号平方积分恒等式（端点值 $A(\kappa_q)=0.264461$，窗口精确左端 $\kappa_q-0.0063677$）；② 窗口上的单向斜率界；③ GAP-2/GAP-4。$(L)$ 侧并行：$\vert U\vert=4$ 与混合 $\alpha$，灌木块闭式。",
]

RBODY = [
    r"**R2338-A（$(U)$ 窗口函数 $A$ 的精确二阶几何与窗口根的严格夹逼；PROVED-符号 / COMPUTATIONALLY_VERIFIED-数值）**：探针头：$\mathcal G=(U)$ 的窗口义务 $H_q(\kappa)\le\beta^*(\kappa_q-\kappa)$（取自 §0.0），对象 = 退火率 $A(\kappa)=H(\kappa)-\kappa\psi(c\kappa)$ 与窗口根 $\delta^*$，量词 = 每 $c$、每单项式（符号）/每锁定常数点（数值），定义域 = ER、$\kappa\in[\kappa_q-\delta^*,\kappa_q]$，状态 `PROVED`（$A',A''$）/`COMPUTATIONALLY_VERIFIED`（$\delta^*$ 表与夹逼，常数取 §1.1 锁定值）。",
    r"**(i) 二阶导修正（PROVED-sympy）**：$A(\kappa)=\kappa\log c-(1-\kappa)\log(1-\kappa)-c\kappa^2/2+1/(2c)$，故 $A'(\kappa)=1+\log(c(1-\kappa))-c\kappa$、$A''(\kappa)=-1/(1-\kappa)-c<0$；R2335-A(iii) 的 $A''=1/(1-\kappa)-c$ 为符号错误（D-373），其“唯一拐点 $\kappa_c=1-1/c$、窗口严格位于凸侧”的判读随之作废。$A$ 在 $(0,1)$ 上严格凹，唯一最大值点由 $A'=0$ 给出 $\kappa^*=1-W(e^{c-1})/c$（$c=3/4/6/8/10$：$0.480951/0.448015/0.384426/0.334103/0.295265$），$A_{\max}=0.688445/0.672654/0.627459/0.581516/0.540576$；危机窗口 $\kappa_q$ 全在递减凹支。",
    r"**(ii) 精确窗口根与严格夹逼（COMPUTATIONALLY_VERIFIED）**：$g(\kappa)=\beta^*(\kappa_q-\kappa)-A(\kappa)$ 严格凸、$g(\kappa_q)=-A(\kappa_q)<0$，故根唯一。由 $A''\ge-M$、$M=1/(1-\kappa_q)+c$ 得 $g(\kappa_q-\delta)\le\delta B-A(\kappa_q)+M\delta^2/2$（$B=\beta^*+A'(\kappa_q)$），于是 $\delta^*\in(\delta_0(1-M\delta_0/(2B)),\delta_0]$，$\delta_0=A(\kappa_q)/B$。锁定常数下：$c=3$ 给 $B=41.499049$、$\delta_0=0.006372765$、区间 $(0.006367667,0.006372765]$、精确根 $0.006367731$；$c=4$ 给 $B=20.830875$、$0.014709817$、$(0.014664646,0.014709817]$、$0.014665456$；$c=6$ 给 $(0.022750027,0.022922747]$、$0.022753805$；$c=8$ 给 $(0.020038560,0.020188808]$、$0.020041278$；$c=10$ 给 $(0.024423633,0.024780468]$、$0.024434503$。§6.4 的 $0.0064/0.0147$ 是线性化 $\delta_0$ 的舍入，精确根略小；R2335-A(iii) 的二阶值 $0.006372$ 用错号 $A''$ 得到，正确二阶值 $0.00636767$。",
    r"**(iii) 与 $(U)$ 的关系（PROVED-逻辑）**：窗口左端是“$H_q\le A$ 单独足够”的边界，左端之外 $E(\kappa)=A(\kappa)-\beta^*(\kappa_q-\kappa)\le0$；窗口内须逐点使用淬火信息，右端点即 $(L)$。本条只把窗口宽度与 $A$ 的几何钉死到 $O(10^{-5})$，不含 $(U)$ 或 $(L)$ 的证明；$(U)$ 的平方积分义务与斜率半边状态不变。",
    r"**(iv) 门（精确）**：`research/r2337/window_geometry.py`，sympy 的 $A'-A'_{\rm target}$ 与 $A''-A''_{\rm target}$ 残差 $0$、$A''-A''_{\rm doc}=2/(\kappa-1)$；mpmath dps $=60$ 的根与区间落盘 `window_geometry.json`（$5$ 个 $c$ 的 bracket 全真、最大值点 $\vert A'(\kappa^*)\vert\le3.2\times10^{-61}$）。诚实项：$\beta^*$ 与 $\theta_{RS}$ 为 §1.1 的锁定数值、非区间算术外包，故 $\delta^*$ 的数值只作窗口量化，不入证明链。",
]

D373 = r"D-373（R2338-A）：R2335-A(iii) 的 $A''=1/(1-\kappa)-c$ 与“唯一拐点 $\kappa_c=1-1/c$、窗口在凸侧”作废，正确为 $A''=-1/(1-\kappa)-c<0$、$A$ 严格凹、唯一最大值 $\kappa^*=1-W(e^{c-1})/c$；§6.4 的窗口分母 $\beta^*-A'(\kappa_q)$ 更正为 $\beta^*+A'(\kappa_q)$；精确根 $0.006367731$（$c=3$）与 $0.014665456$（$c=4$）及严格区间见 R2338-A。"


def build_rblock(dl, db):
    return RBODY + ["(Δ行 +%d, ΔB +%d)" % (dl, db)]


def assemble(old, dl, db):
    lines = old.split('\n')
    # 1. §0.0 block
    starts = [i for i, l in enumerate(lines) if l.startswith('最新 R = R2337-A')]
    assert len(starts) == 1, starts
    i0 = starts[0]
    assert lines[i0 + 1] == ''
    assert lines[i0 + 2].startswith('结论：')
    assert lines[i0 + 3] == ''
    assert lines[i0 + 4].startswith('下一步（$(U)$ 侧，按序）')
    lines = lines[:i0] + NEW0 + lines[i0 + 5:]
    # 2. §6.4 denominator fix (single line)
    fix = [i for i, l in enumerate(lines) if l.startswith('无条件窗口：')]
    assert len(fix) == 1, fix
    jf = fix[0]
    assert lines[jf].count(r"\beta^*-A'(\kappa_q)") == 1
    lines[jf] = lines[jf].replace(r"\beta^*-A'(\kappa_q)",
                                  r"\beta^*+A'(\kappa_q)")
    # 3. R block before ## 6
    tops = [i for i, l in enumerate(lines) if l == '## 6 严格下界机器']
    assert len(tops) == 1, tops
    j = tops[0]
    assert lines[j - 1] == ''
    lines = lines[:j] + build_rblock(dl, db) + [''] + lines[j:]
    # 4. D-373 before §11.3 heading
    h3 = [i for i, l in enumerate(lines)
          if l == '### 11.3 口径与实现踩坑（D 表精简）']
    assert len(h3) == 1, h3
    k = h3[0]
    assert lines[k - 1] == ''
    lines = lines[:k] + [D373, ''] + lines[k:]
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
    assert '最新 R = R2338-A' in new
    assert new.count('R2338-A') >= 2
    new.encode('utf-8').decode('utf-8')
    bdir = os.path.join(ROOT, 'logs', 'backups')
    os.makedirs(bdir, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    bak = os.path.join(bdir, '随机图去环数_before_R2338_%s.md' % stamp)
    shutil.copy2(DOC, bak)
    tmp = DOC + '.tmp_r2338'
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
