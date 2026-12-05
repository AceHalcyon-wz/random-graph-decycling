import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2107.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2107-A（修正靶下的定义域 Hall 闭合：移动族三处实现缺陷定位；$C_5$--$C_7$ 与 $K_{3,3}$ 逐桶零失败）.**

(i) 移动族修正：旧 `strict.py`/`strict_hall.py`/`hall3c.py` 的移动枚举有三处实现缺陷——只枚举 $G\setminus F$ 方向的单边搬移（漏 $F\to G$ 方向）、臂搬移要求整条臂含于一侧（漏"臂减去与另一侧共有部分"）、配合 D-349 的类标号倒置与 D-350 的错误像集。故 R2078-A/R2079-A/R2099-A/R2100-A/R2102-A 的 Hall/锁死/宽度读数一律作废；修好三点后同一批三元组由失败转为零失败。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：靶 $T_{\rm c}\succeq0$、真类标号、像集 $\mathrm{GOOD}$ 七格、移动族 = 每条对称差边的双向单边搬移，加三臂的"整臂/臂减 $F$/臂减 $G$"双向搬移，再加转置；在定义域（$uv,vw\notin E$）的全部三元组上逐边重集桶 Hall 零失败：$C_5$（$1$ 三元组，$44$ 桶）、$C_6$（$4$，$564$）、$C_7$（$10$，$4\,083$）、$K_{3,3}$（$2$，$6\,216$）；坏对全部有移动（nomove $=0$）。

(iii) 推论（条件性 `PROVED`）：上述图族的定义域三元组上 $T_{\rm c}\succeq0$ 成立（逐桶单射证书）。

(iv) 勘误 D-351（`FALSE`，口径）：R2106-A(vi) 的残余刻画过窄。真中心 $m$ 可与终端重合，此时对应臂为空：$C_5$ 取 $(0,2,4)$ 有 $m=v$、$K_{3,3}$ 取 $(0,1,2)$ 的失效坏对恒有 $m=u$。故残余应表述为"三臂搬移均失效"，而非"$A_v$ 落在 $G$ 的 $v$-分量内"；空臂情形由另两臂处理（像格随之受限）。

(v) 未决（`OPEN`）：稠密图定义域三元组（$Q_3$、Petersen、$K_{4,4}$）的桶级 Hall；以及显式规范单射（当前证书用增广路匹配，未给出闭式选择规则）。

状态：(i) 缺陷定位；(ii)(iii) 门与条件性结论；(iv) 口径勘误；(v) 未决。$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2106-A')
L7 = L7.replace('最新 R = R2106-A', '最新 R = R2107-A', 1)
clause = ('；修正移动族（双向单边 $+$ 臂减共有）下定义域 Hall 于 $C_5$--$C_7$、$K_{3,3}$ 逐桶零失败，'
          r'三处实现缺陷已定位（R2107-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2107-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-11-01 五次改写')]
assert len(qlines) == 1, qlines
NEWQ = (r"（2026-11-01 六次改写：靶 $T_{\rm c}\succeq0$ 不变；修正移动族后定义域 Hall 已在 $C_5$--$C_7$、$K_{3,3}$ 上"
        r"逐桶零失败（R2107-A），说明旧读数的失败全是实现缺陷（D-349/D-350/D-351）而非结构障碍。"
        r"队列：① 稠密图定义域三元组（$Q_3$、Petersen、$K_{4,4}$）的桶级 Hall；"
        r"② 把增广路证书换成**显式规范单射**（以最靠终端的跨分量边为规范选择，并解碰撞）；"
        r"③ 若两轮内不闭合，按 §12.6 丙路径收束。）")
tl = t.split('\n')
tl[qlines[0]] = NEWQ
t = '\n'.join(tl)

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
