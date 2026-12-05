import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2130.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2130-A（判否 D-358：零点定理是 $1$-割专属；$2$-割上 $T_{\rm c}$ 非零但为平方）.**

(i) 判否（`COMPUTATIONALLY_VERIFIED`）：两三角形共边 $01$（顶点 $\{0,1,2\}$ 与 $\{0,1,3\}$），取 $(u,v,w)=(2,0,3)$——割对 $\{0,1\}$ 把 $u$ 与 $w$ 分开——得 $T_{\rm c}=t^{2}(1+t)^{2}\ne0$；取 $v=1$（割对另一顶点）同值。故 R2128-A 的零点定理**不能**推广到 $2$-分离。

(ii) 对照：同图的 $(2,0,1)=t+5t^{2}+8t^{3}+4t^{4}$、$(0,2,3)=t+8t^{2}+19t^{3}+16t^{4}$ 均全非负；唯一零例仍是 $1$-割配置。

(iii) 结构观察：$(2,0,3)$ 的值恰为完全平方 $[t(1+t)]^{2}$；$(2,1,3)$ 同。这与圈族（R2109-A）、蜘蛛族（R2128-A 副产物）的平方因子现象一致，提示 $2$-割上若存在乘积律，其两侧因子必须含 $R_{\{0,1\}}$ 类贡献而非仅 $Z$。

(iv) 状态：$1$-割零点定理 `PROVED`（R2128-A）；$2$-割版本 `FALSE`（D-358）；一般图 $T_{\rm c}\succeq0$ 仍 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2129-A')
L7 = L7.replace('最新 R = R2129-A', '最新 R = R2130-A', 1)
clause = ('；判否 D-358：零点定理是 $1$-割专属，$2$-割上 $T_{\rm c}$ 非零但为平方（R2130-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2130-A' not in L7:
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
