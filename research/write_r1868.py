# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1868-A（D-306：两图超加性否证；`COMPUTATIONAL` no-go）**：由 R1867-A，$(BL)$ 是超加性 $Q(c+c')\succeq Q(c)+Q(c')$。自然的问题是它是否对**任意两张图**的计数向量成立（若成立，$(BL)$ 就是纯代数事实，无需收缩结构）。**答：否**。同一 $n$、同一终端三元组下随机取两张图 $G_1,G_2$（$n\in\{4,5,6\}$，$m\in[2,n+2]$），$200$ 对中 **$55$ 对违例**；最小例：
$$n=5,\ G_1=\{01,04,03\},\ G_2=\{04,02,14\},\ (u,v,w)=(1,4,2),\quad Q(c_1+c_2)-Q(c_1)-Q(c_2)=-t^5-2t^4-t^3 .$$
**结论（D-306）**：$(BL)$ **必须**使用收缩关系——即 $c'=c(H/g)$ 是「$g$ 两端在 $F$ 中不连通」这一**子族**的计数（$n_\tau(H+g)-n_\tau(H)=t\,n_\tau(H/g)$，R1861-A 的递推），任何只依赖「$c,c'\succeq0$」或其弱形式（$c'\preceq c$，本已在 D-305(a) 判否）的证明都不可能成立。这把 $(BL)$ 的可用信息精确框定为：**五型计数的收缩递推 $+$ 每型的 $g$-分裂结构**。
**当前 $(BL)$ 的完整状态（本轮小结，便于接手）**：已证 $=$ R1861-A 的递推与分解、R1862-A 的终端对边跳变（两对精确不变、第三对增量 $tA(2E+(1+t)A)$）、R1863-A/R1865-A 的五项形、R1864-A 的 $\Phi=2\Delta(H/g)+\mathrm{polar}(c-c',c')$、R1867-A 的超加性形式；已否 $=$ D-305（$\delta\succeq0$、$(BL2)$）、D-306（两图超加性）；**未证** $=$ $\Phi\succeq0$ 本身，门已达 $n\le9$ 的 $331/331$ 与 $n\le8$ 的 $310/310$。
**门**：两图超加性测试（$200$ 对，$55$ 违例，最小例已列）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1868.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1868 本轮差分**：%d 行 / %d B（相对 R1867 后基线 3204 行 / 688998 B）；增量 $=$ §9.8 的 R1868-A（D-306 两图超加性否证 $+$ $(BL)$ 状态小结）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1868-A / D-306)** 两图超加性 $Q(c_1+c_2)\succeq Q(c_1)+Q(c_2)$ **假**（$55/200$，最小例 $n=5$、$G_1=\{01,04,03\}$、$G_2=\{04,02,14\}$、$(1,4,2)$：$-t^5-2t^4-t^3$）⟹ $(BL)$ 必须用收缩递推与 $g$-分裂结构。""")
if 'R1868-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1868（D-306）**：两图超加性测试（$200$ 对，$55$ 违例）。"""
if 'R1868（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1868-A / D-306**：两图超加性**假**（$55/200$，最小例 $n=5$、$G_1=\{01,04,03\}$、$G_2=\{04,02,14\}$、$(1,4,2)$ 给 $-t^5-2t^4-t^3$）⟹ $(BL)$ 必须用收缩递推 $+$ $g$-分裂结构。附 $(BL)$ 全状态小结。\n')
if 'R1868-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
