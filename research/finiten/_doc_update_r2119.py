import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2119.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2119-A（规范规则的覆盖与碰撞：路径支零碰撞、修复支才是碰撞源；覆盖在 $C_5$--$C_7$、$K_{3,3}$ 上完整）.**

(i) 规则（定义）：坏对 $(F,G)$ 先试规范对偶搬移（$G$ 的 $v$--$w$ 路整体搬入 $F$）；不适用时按边序取第一条可行的单边搬移（双向）。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：覆盖完整——$C_5$、$C_6$、$C_7$、$K_{3,3}$ 全部坏对都有像（nomove $=0$，坏对分别 $90,1\,644,17\,080,21\,504$）。

(iii) 碰撞分布：碰撞 $6/90$、$187/1\,644$、$2\,706/17\,080$、$2\,666/21\,504$，即失败桶 $6/59$、$137/806$、$1\,495/6\,261$、$1\,231/7\,322$。由 R2118-A(iii)，路径支零碰撞，故全部碰撞出自修复支（或路径支像与修复支像相撞）。

(iv) 结论：注入路线的剩余工作精确化为"修复支的规范并列规则"——只需在单边修复上引入与桶内结构一致的二次排序（如按被搬边的端点序），使修复像与路径像互不重叠。覆盖与路径支单射均已就位。

(v) 状态：$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`；注入证书的完整版只差并列规则。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2118-A')
L7 = L7.replace('最新 R = R2118-A', '最新 R = R2119-A', 1)
clause = ('；规范规则覆盖完整、路径支零碰撞，碰撞全在修复支（R2119-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2119-A' not in L7:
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
