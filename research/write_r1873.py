# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1873-A（路的五型计数闭式；`PROVED`）**：设 $H=P_n$（边 $i\sim i+1$），终端 $(u,v,w)=(0,1,n-1)$。则
$$A=(1+t)^{n-2}-t^{n-2},\qquad B=t\,A,\qquad B'=t^{n-2},\qquad E=0,\qquad D=t^{n-1}.$$
**证明**（三行）：路的一切边子集都是森林，故型只由两件事决定——$(0,1)\in F$ 与否、以及子路 $1\!\to\!n-1$ 的全部 $n-2$ 条边是否全在 $F$。$u\sim v\iff(0,1)\in F$；$v\sim w\iff$ 子路全在；$u\sim w\iff$ 两者兼具。(i) 若 $(0,1)\notin F$ 且子路不全：型 $A$，计数 $(1+t)^{n-2}-t^{n-2}$；(ii) 若 $(0,1)\in F$ 且子路不全：型 $B$，计数 $t\big[(1+t)^{n-2}-t^{n-2}\big]$；(iii) 若 $(0,1)\notin F$ 且子路全：型 $B'$，计数 $t^{n-2}$；(iv) 两者兼具：型 $D$，计数 $t^{n-1}$；(v) $E$ 需 $u\sim w$ 而 $v\not\sim w$，即子路全在而 $(0,1)\notin F$ 又不 $u\sim w$，矛盾（$u\sim w$ 恰需两者），故 $E=0$。$\square$
**推论**：$\Delta(P_n)=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$ 中 $C_{uw}=E+D=D$、$C_{uvw}=D$，故 $\Delta(P_n)=(B+D)(B'+D)-Z(D-E)$ 可直接由上式代入，得 $t$ 的显式多项式——这与 R1846-A 的树闭式（此处 $\alpha=0,\beta=0,\gamma=n-2$，故 $\Delta(T)=0$）**一致**：因 $\beta=0$，$\Delta(P_n)$ 应为 $0$。数值核对：$n=6$ 时 $B+D=t+4t^2+6t^3+4t^4+t^5$、$B'+D=t^4+t^5$、$Z(D-E)$ 二者相乘相等 ⟹ $\Delta=0$ ✓。
**收缩侧数据（供证明 R1871-A 的闭式）**：$P_6/(0,j)$（$u,v,w$ 为 $\{0\equiv j,1,5\}$）的五型计数：$j=2$：$(1+3t+3t^2,\ 2t+6t^2+6t^3,\ 0,\ t^3,\ 2t^4)$；$j=3$：$(1+4t+4t^2,\ t+5t^2+6t^3,\ 0,\ t^2+2t^3,\ t^3+3t^4)$；$j=4$：$(1+3t+3t^2,\ t+3t^2+4t^3,\ 0,\ t+3t^2+3t^3,\ t^2+3t^3+4t^4)$；$j=5$：$(0,0,0,\ 1+4t+6t^2+4t^3,\ t+4t^2+6t^3+5t^4)$。**注意 $B'\equiv0$**（收缩图的合并顶点落在每条 $u$–$w$ 路上，故「$v\sim w$ 而 $u$ 独立」不可能）。
**门**：$n=3..10$ 全 $8/8$ 与闭式逐项相等（`r1873_path_counts.py` 逻辑见 R1871 脚本族）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1873.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1873 本轮差分**：%d 行 / %d B（相对 R1872 后基线 3246 行 / 697858 B）；增量 $=$ §9.8 的 R1873-A（路的五型计数闭式 `PROVED` $+$ 收缩侧数据）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1873-A)** 路 $P_n$、终端 $(0,1,n-1)$ 的五型计数闭式 `PROVED`：$A=B/t=(1+t)^{n-2}-t^{n-2}$、$B'=t^{n-2}$、$E=0$、$D=t^{n-1}$；收缩图 $P_n/(0,j)$ 的 $B'\equiv0$。""")
if 'R1873-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1873（路的五型闭式）**：$A=B/t=(1+t)^{n-2}-t^{n-2}$、$B'=t^{n-2}$、$E=0$、$D=t^{n-1}$（`PROVED`，$8/8$）。"""
if 'R1873（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1873-A**：路 $P_n$、终端 $(0,1,n-1)$ 五型闭式 `PROVED`：$A=B/t=(1+t)^{n-2}-t^{n-2}$、$B\'=t^{n-2}$、$E=0$、$D=t^{n-1}$；收缩侧 $B\'\equiv0$。手推时曾把 $B$ 写成与 $A$ 相同（漏 $t$ 因子），由 $8/8$ 门纠正。\n')
if 'R1873-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
