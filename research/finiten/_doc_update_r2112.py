import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2112.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2112-A（$A_e$ 两支不可逐项比较：$Z^{\bullet}\succeq Z^{\circ}$ 零违例，而 $R,D$ 的同类比较大量失败——D-353）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，随机 $n=4$--$6$、全部边与随机三终端，$1\,627$ 例）：$Z^{\bullet}\succeq Z^{\circ}$，即"避开 $e$ 的森林权和"总不小于"含 $e$ 者"（均匀权重），零违例。

(ii) 判否 D-353（`COMPUTATIONALLY_VERIFIED`）：$R^{\bullet}_{xy}\succeq R^{\circ}_{xy}$ 与 $D^{\bullet}\succeq D^{\circ}$ **不成立**：$R_{uv}$ 失败 $1\,213$ 例、$R_{vw}$ $1\,201$ 例、$R_{uw}$ $1\,182$ 例、$D$ $1\,372$ 例（各在 $1\,627$ 例中）。原因是收缩 $e$ 只增连通：含 $e$ 的一支反而更大。

(iii) 机理：$A_e$ 的正项含 $R^{\circ}$、负项含 $D^{\circ}$，二者方向相反，故不能按同名单量逐项抵消。这正是 D-352 的成因，也排除了"用 $Z^{\bullet}\succeq Z^{\circ}$ 救场"的捷径。

(iv) 结论：$A_e\succeq0$ 的证明必须使用 $R$ 与 $D$ 之间的交叉配对（如 $D^{\circ}\le R^{\circ}_{uv}$、$D^{\circ}\le R^{\circ}_{vw}$ 同时成立），而非同名单量的单调性。

(v) 状态：$A_e\succeq0$ 仍 `CONJECTURAL`；本块为结构限制。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2111-A')
L7 = L7.replace('最新 R = R2111-A', '最新 R = R2112-A', 1)
clause = ('；$Z^{\\bullet}\\succeq Z^{\\circ}$ 门零违例、$R^{\\bullet}\\succeq R^{\\circ}$ 判否 D-353（R2112-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2112-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk:
        break
    blk = newblk
t = t.replace(A6, blk + A6, 1)

TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB):
        t = tt
        break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'):
    t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block lines', blk.count('\n'), 'bytes', len(blk.encode('utf-8')))
