import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2114.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2114-A（乘积恒等式的判据与第二个已证族：割边且终端同侧；越界判否 D-354）.**

(i) 判据引理（`PROVED`）：$A_e=2T_{\rm c}(H/e)$ 成立当且仅当五个类权和在"避开 $e$"与"含 $e$"两支相等，即 $Z^{\bullet}=Z^{\circ}$、$R^{\bullet}_{uv}=R^{\circ}_{uv}$、$R^{\bullet}_{vw}=R^{\circ}_{vw}$、$R^{\bullet}_{uw}=R^{\circ}_{uw}$、$D^{\bullet}=D^{\circ}$。充分性由 $A_e$ 的六项直接代入得 $2(R_{uv}R_{vw}+ZR_{uw}-2ZD)$；必要性由 $T_{\rm c}$ 对五个和的多重仿射性。

(ii) 已证族（`PROVED` + 门）：(a) 叶边（$e=(x,y)$、$y$ 为叶且非终端）；(b) 割边且三终端全在同一侧。两者都由"两支的森林与类权一一对应"验证：叶情形 $y$ 孤立对 $y$ 被缩掉；割情形 $H-e$ 与 $H/e$ 的森林同构（终端全在一侧故 $R,D$ 自动相等）。门：两族各 $100/100$ 例恒等式精确成立。

(iii) 推论（`PROVED`）：上述两类边上 $A_e\succeq0$，故 $T_{\rm c}\succeq0$ 对"可反复剥离这两类边"的一切图成立（剥离后 $H/e$ 更小、$H-e$ 更小，归纳可用）。

(iv) 判否 D-354（`COMPUTATIONALLY_VERIFIED`）：终端跨两侧的割边上恒等式不成立（$234$ 成 / $163$ 败），度二尖边亦大面积失败（$102$ / $405$）。故判据 (i) 的两族是"两支同构"的完整边界，度二与跨侧割边须另行处理。

(v) 状态：$A_e\succeq0$ 在叶/同侧割边族上 `PROVED`；一般情形 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2113-A')
L7 = L7.replace('最新 R = R2113-A', '最新 R = R2114-A', 1)
clause = ('；$A_e=2T_{\\rm c}(H/e)$ 的判据与第二族（割边且终端同侧，两族各 $100/100$），越界判否 D-354（R2114-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2114-A' not in L7:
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
