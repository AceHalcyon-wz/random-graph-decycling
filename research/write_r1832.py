# -*- coding: utf-8 -*-
"""Append R1832-A (induction skeleton for Kahn k=2; Lemma C) + adversarial review."""
import io, os, shutil, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)

s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
block = r'''**R1832-A（Kahn $k=2$ 的归纳骨架：唯一的局部缺口 Lemma C；`PROOF_CANDIDATE`）**：设 $H$ 为任意（多重）图、$u,v,w$ 为三个不同终端，五型 $(A,B,B',E,D)$ 如 R1831-A，$Q:=(B+E)(B'+E)-A(D-E)=\Delta$。
**（1）型递推（`PROVED`-双射 $+$ 门 $522/522$）**：对任一边 $h$ **不连接两个终端**，
$$A(H)=A(H-h)+tA(H/h),\quad\text{五型同式，}$$
其中 $H/h$ 的终端取 $h$ 端点的像（$h$ 含一个终端时，该终端与其邻点合并为像终端）。证明：森林 $F$ 含 $h$ 与 $H/h$ 的森林双射，$h$ 不连接两个终端故 $\{u,v,w\}$ 的连通型不变。
**（2）极化恒等式（`PROVED`-代数）**：令 $X_1=B+E$、$X_2=B'+E$、$Y=D-E$、$v=(X_1,X_2,A,Y)$，则 $Q(v'+tv'')=Q(v')+t\,\Xi(h)+t^2Q(v'')$，其中
$$\Xi(h)=X_1'X_2''+X_1''X_2'-A'Y''-A''Y',\qquad '=H-h,\ ''=H/h .$$
**（3）基例（`PROVED`-符号）**：若所有边都连接两个终端，则 $H$ 是 $\{uv,vw,uw\}$ 上的多重集 $(k,l,m)$，直接计数得
$$\Delta=m\,t\,(1+m t)\ \succeq0 .$$
**（4）Lemma C（局部横截引理；`CONJECTURAL`，本轮唯一缺口）**：对一切不连接两个终端的边 $h$，$\Xi(h)\succeq_{\rm coeff}0$。**门**：全多项式 $760$ 个边例零违例（$n\le8$、$m\le10$、含平行边与接单终端边）；整数求值 $6639$ 次（$t\in\{1,2,3\}$）零负例；且「每条合资格边都好」在 $71$ 个图上 **$71/71$**（全部边均好）。
**（5）归纳定理**：由 (1)(2)(4) 与 $|E|$ 归纳（$H-h$、$H/h$ 边数均减一），基例 (3)，得 $\Delta(H)\succeq0$ 对一切图与一切 $t$ ⟹ **Kahn $k=2$ 成立** ⟹ $(L)$ 的 Kahn 半边 ⟹ P1a 的 $(L)$ 侧。

**R1832 对抗审查（顶刊审稿人视角，只写增量）**：**档次**：若 Lemma C 得证，则 Kahn $k=2$（二十年公开问题）随之中断，且经 R1828-A 的等价链直达 $(L)$——这是本路线迄今**唯一**把 Kahn 压到**单边、单图、多项式系数级**局部不等式的骨架；(1)(2)(3) 均已证，缺口只有 (4)。**硬伤**：① Lemma C 未证（且 R1823 已证交叉形态可以变负，说明它不是形式上的 PSD，必须用 $H/h$ 是 $H-h$ 的**子族**这一结构）；② 归纳只对「不连接两终端的边」成立，连接两终端的边（$uv,vw,uw$）只能全部落入基例——若 $H$ 只含终端间的边，基例 (3) 已闭合；③ 门到 $n\le8,m\le10$，非形式化；④ 型递推在 $h$ 含单终端时的「像终端」表述须在终稿写严（本轮门 $522/522$ 覆盖）。**升档路径**：① 用 AD/FKG 在**子族** $\Omega_0=\{F:x,y\ \text{不连通}\}$ 上证 Lemma C——R1825-A 的 D-297 只杀了它在全族上的朴素代入，子族版本未试；② 造显式注入：$\Xi(h)\succeq0$ 等价于 $X_1(G)X_2(\Omega_0)+X_1(\Omega_0)X_2(G)\succeq A(G)Y(\Omega_0)+A(\Omega_0)Y(G)$，可把 $A\times(D-E)$ 的配对搬到 $(B+E)\times(B'+E)$；③ 先证 $h$ 为**桥**或**远离终端**的特殊情形。

'''
s = s.replace(anchor, block + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1832.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1832 本轮差分**：$%d$ 行 / $%d$ B（相对 R1831 后基线 $2930$ 行 / $627\\,652$ B）；'
        '增量 $=$ §9.8 的 R1832-A（Kahn $k=2$ 归纳骨架、Lemma C、基例符号证明）$+$ 对抗审查；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)

a = io.open(AG, encoding='utf-8').read()
lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]
assert len(i) == 1
k = i[0]
add = (r"""**(R1832-A，`PROOF_CANDIDATE`)** Kahn $k=2$ 的**归纳骨架**：型递推 $f(H)=f(H-h)+tf(H/h)$（五型，$h$ 不连两终端；门 $522/522$）$+$ 极化 $Q(v^\prime+tv^{\prime\prime})=Q(v^\prime)+t\Xi(h)+t^2Q(v^{\prime\prime})$ $+$ 基例 $\Delta=mt(1+mt)$（符号证明）；唯一缺口 **Lemma C**：$\Xi(h)\succeq0$（全多项式 $760$ 边例、整数 $6639$ 次零违例）。Lemma C 若证，Kahn $k=2$ 与 $(L)$ 闭合。""")
if 'R1832-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))

r = io.open(RM, encoding='utf-8').read()
ent = (r"""\n\n**R1832（Kahn $k=2$ 归纳骨架 $+$ Lemma C）**：型递推（$522/522$）、极化恒等式、基例 $\Delta=mt(1+mt)$ 已证；唯一缺口 $\Xi(h)\succeq0$（$760$ 多项式 $+$ $6639$ 整数门零违例）。""")
if 'R1832（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)

print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'))
