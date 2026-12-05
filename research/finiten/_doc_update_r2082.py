import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2082.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2082-A（3-连通 $n=7,m=12$ 的反例读数：两族移动有锁死对 $3$ 与桶级 Hall 失败 $7$，但 $T\succeq0$ 在同一图上仍成立；D-344）.**

(i) 读数（`COMPUTATIONALLY_VERIFIED`）：一个随机 $3$-连通 $n=7,m=12$ 实例（三点 $(0,1,5)$）：坏对 $155\,052$、桶 $38\,906$；在"单边转移 $+$ 四类臂重分配"的两族移动下，存在 **$3$ 个锁死对** 与 **$7$ 个桶的 Hall 失败**。

(ii) 同图的 $T$ 系数：$40\,501$ 个边重集，**最小系数 $0$、负系数 $0$**。故 (i) 的失败来自**移动族不足**，不是"正对少于坏对"；$T\succeq0$ 在该图上成立。

(iii) 判否 D-344：R2073-A 的"零锁死"与 R2078-A/R2079-A 的"桶级 Hall 零失败"都是**实例读数**，不能当作普遍断言——本条给出反例。$T\succeq0$ 的证明不能以"两族移动 $+$ Hall"作唯一框架。

(iv) 对照（`COMPUTATIONALLY_VERIFIED`）：另一个随机 $3$-连通 $n=8,m=12$ 实例：坏对 $338\,940$、桶 $60\,418$，零锁死、零失败。故该缺陷与规模、结构相关而非单调；不能由小例外推。

(v) 读法：出路有二——(甲) 扩大移动族（允许一次移动多条边，或允许经中间图的两步移动），(乙) 放弃注入论证，改用 R2074-A 的紧桶精确相消（把紧桶上的双射按结构逐族构造）。二者都不改变主靶 MTP。

状态：(i)(ii) 读数；(iii) 判否 D-344；(iv) 对照；(v) 读法；$T\succeq0$ 仍 `CONJECTURAL`（注入框架需扩大），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2081-A')
L7 = L7.replace('最新 R = R2081-A', '最新 R = R2082-A', 1)
clause = (chr(65307) + '两族移动在 $3$-连通 $n=7,m=12$ 上出现锁死 $3$ 与桶级 Hall 失败 $7$'
          r'（同图 $T\succeq0$ 仍成立），记 D-344（R2082-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2082-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause[1:] + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

blk = BLOCK_HEAD.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK_HEAD.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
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
assert t.count(chr(9)) == 11
open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block:', blk.count('\n'), 'lines', len(blk.encode('utf-8')), 'B')
