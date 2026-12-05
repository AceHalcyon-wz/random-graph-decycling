import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2115.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2115-A（$A_e$ 的割点分解：$A_e=2Z(H_2-e)Z(H_2/e)T_{\rm c}(H_1)$；终端无关块上的边全部闭合）.**

(i) 定理（`PROVED`）：设 $H=H_1\cup_xH_2$ 以割点 $x$ 相接（$H_1\cap H_2=\{x\}$），三终端全在 $H_1$，$e\in E(H_2)$。则
$$A_e(H)=2\,Z(H_2-e)\,Z(H_2/e)\,T_{\rm c}(H_1).$$
证明：割点分解给 $Z(H)=Z_1Z_2$、$R^{xy}(H)=R^{xy}_1Z_2$、$D(H)=D_1Z_2$；$e\in H_2$ 时 $Z(H-e)=Z_1Z(H_2-e)$、$Z(H/e)=Z_1Z(H_2/e)$，$R,D$ 同型；代入 $A_e$ 六项得 $Z(H_2-e)Z(H_2/e)\,[2R_1^2+2Z_1R_1-4Z_1D_1]=2Z(H_2-e)Z(H_2/e)T_{\rm c}(H_1)$。

(ii) 推论（`PROVED`）：若 $T_{\rm c}(H_1)\succeq0$，则 $A_e(H)\succeq0$ 对一切"所在块不含终端"的边成立。叶边（块为悬挂边）与同侧割边（块为桥）都是特例，R2113-A 与 R2114-A 的族统一为这一条。

(iii) 门（`COMPUTATIONALLY_VERIFIED`）：$H_1=C_4$（终端 $0,1,2$）、$H_2$ 为挂在 $x=3$ 的三角形、$e$ 为 $H_2$ 内非割点边；随机整数权 $20$ 组，恒等式逐值精确成立（$0$ 失配）。

(iv) 归约：$A_e\succeq0$ 的剩余靶收窄为"$e$ 所在块至少含一个终端"的图，即素块内含终端的情形；再配合 R2024-A 的 $3$-连通归约，最终只剩 $3$-连通素块。

(v) 状态：$A_e\succeq0$ 在终端无关块上 `PROVED`；素块内含终端者 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2114-A')
L7 = L7.replace('最新 R = R2114-A', '最新 R = R2115-A', 1)
clause = ('；割点分解 $A_e=2Z(H_2-e)Z(H_2/e)T_{\rm c}(H_1)$ 使终端无关块上的 $A_e\succeq0$ 闭合（R2115-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2115-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7; t = '\n'.join(lines)
qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-11-01 九次改写')]
assert len(qlines) == 1
NEWQ = (r"（2026-11-02 十次改写：靶经 R2110-A 归约为 $A_e\succeq0$；R2113-A/R2114-A/R2115-A 已把"
        r"叶边、同侧割边、终端无关块三类边全部闭合，剩余为：所在素块含终端的情形。"
        r"队列：① 素块内含终端的 $A_e$：先做 $K_4$、$Q_3$、$K_{3,3}$ 上的逐边 $A_e$ 全量门，再试"
        r"把 $A_e$ 写成该块内两条边的 $T_{\rm c}$ 组合；② 2-和分解下的 $A_e$（仿 R1994-A/R2019-A）；"
        r"③ 若两轮内不闭合，按 §12.6 丙路径收束。）")
qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-11-01 九次改写')]
tl = t.split('\n'); tl[qlines[0]] = NEWQ; t = '\n'.join(tl)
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
