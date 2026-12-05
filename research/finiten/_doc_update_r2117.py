import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2117.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2117-A（分离事件读法的简化靶：六好二坏，逐桶 Hall 在 $C_5$--$C_7$、$K_{3,3}$ 上零失败）.**

(i) 化简（`PROVED`）：把 $Z_{u\nsim v}Z_{v\nsim w}-Z_5Z$ 按类展开，双计部分相消后得
$$\mathrm{GOOD}''=\{(\mathrm{vw},\mathrm{uv}),(\mathrm{vw},\mathrm{uw}),(\mathrm{vw},5),(\mathrm{uw},\mathrm{uv}),(\mathrm{uw},\mathrm{uw}),(\mathrm{uw},5)\},\qquad
\mathrm{BAD}''=\{(5,1),(5,\mathrm{vw})\}.$$
即只须把"$F$ 全分离、$G$ 全连通或 $v\sim w$"的对单射到"$F$ 为 $v\sim w$ 或 $u\sim w$、$G$ 为 $u\sim v$ 或 $u\sim w$ 或全分离"的对；坏集只有两格。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：用 R2108-A 的 $v_3$ 移动族（双向单边、三臂整/差、臂前缀后缀、转置），逐边重集桶 Hall 零失败：$C_5$（$90$ 坏对，$59$ 桶）、$C_6$（$1\,644$，$806$）、$C_7$（$17\,080$，$6\,261$）、$K_{3,3}$（$21\,504$，$7\,322$）。

(iii) 坐标依赖（`COMPUTATIONALLY_VERIFIED` 判否 D-356）：若不做双计相消、直接用九格好集与五格坏集（$F$ 全分离乘任意 $G$），同一移动族失败（$C_5$ $9/124$ 桶、$C_6$ $96/1\,828$、$C_7$ $580/15\,451$、$K_{3,3}$ $128/10\,220$）。故注入证书对坐标选择敏感：同一多项式的不同类分解给出不同难度的匹配问题。

(iv) 意义：$T_{\rm c}\succeq0$ 换坐标后，坏集从"一端一类"缩到两格，"好集"扩到六格；这是本弧首次得到**比原式更易注入**的等价靶，也是后续纸面证明的首选坐标。

(v) 状态：两坐标下 $T_{\rm c}\succeq0$ 均 `CONJECTURAL`；简化靶的逐桶 Hall 在所列图族上零失败。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2116-A')
L7 = L7.replace('最新 R = R2116-A', '最新 R = R2117-A', 1)
clause = ('；分离读法的简化靶（六好二坏）逐桶 Hall 在 $C_5$--$C_7$、$K_{3,3}$ 零失败，坐标依赖判否 D-356（R2117-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2117-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7; t = '\n'.join(lines)
blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n'); nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk: break
    blk = newblk
t = t.replace(A6, blk + A6, 1)
TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB): t = tt; break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'): t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
