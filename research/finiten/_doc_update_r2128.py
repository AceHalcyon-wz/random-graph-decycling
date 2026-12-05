import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2128.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2128-A（零点定理：若 $v$ 把 $u$ 与 $w$ 分开，则 $T_{\rm c}\equiv0$；证明与两族门）.**

(i) 定理（`PROVED`）：设 $v$ 是割点且 $u,w$ 落在 $H-v$ 的不同分量，则 $T_{\rm c}(H)\equiv0$。

证明：此时 $H=H_u\cup_v H_w$，且任何 $u$--$w$ 路必过 $v$，故 $u\sim w\Rightarrow u\sim v\sim w$，于是类 $uw$ 为空：$c=0$。写 $X=R^{uv}_{H_u}$、$U=Z_{H_u}-X$、$Y=R^{vw}_{H_w}$、$V=Z_{H_w}-Y$，则四个非空类满足 $(n,a,b,e)=(XY,\,XV,\,UY,\,UV)$，故 $T_{\rm c}=ab-ne=XYUV-XYUV=0$。

(ii) 门（`COMPUTATIONALLY_VERIFIED`；DP 与暴力枚举两路一致）：路径上 $v\in P(u,w)$ 的三种配置（$0,1,3$、$0,2,3$、$0,1,2$，$L=3$）$T_{\rm c}\equiv0$；两三角形共顶点时取 $(u,v,w)=(1,0,3)$（$v$ 为割点且分离 $u,w$）$T_{\rm c}\equiv0$；对照组 $(0,1,3)$、$(1,3,0)$、$(1,0,2)$ 均非零，与"不分离"一致。

(iii) 推论：$T_{\rm c}\succeq0$ 在"$v$ 分离 $u,w$"的全部配置上自动成立（取等）。故纸面口只涉及**没有单点分离 $u,w$** 的配置，即 $u$–$w$ 的 $2$-连通化情形；这与 R1994-A 的割点跨块 $\Phi\equiv0$ 同型，并给出 $T_{\rm c}$ 侧的对应版本。

(iv) 副产物：树上有闭式——$v$ 在 $u$--$w$ 路上时 $T_{\rm c}\equiv0$；其余情形（以 $v$ 为端点的路径）为 $[t(1+t)]^{d(u,w)}Z(C_{d(v,w)})^{2}$（已验证 $L\le7$ 全部内点）。

(v) 状态：零点定理 `PROVED`；一般图 $T_{\rm c}\succeq0$ 仍 `CONJECTURAL`，但敌手面已缩为"无单点分离"。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2127-A')
L7 = L7.replace('最新 R = R2127-A', '最新 R = R2128-A', 1)
clause = ('；零点定理：$v$ 分离 $u,w$ 时 $T_{\rm c}\equiv0$（PROVED），纸面口缩为无单点分离（R2128-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2128-A' not in L7:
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
