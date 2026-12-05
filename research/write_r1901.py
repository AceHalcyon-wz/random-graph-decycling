# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1901-A（$\Phi$ 继承 $\Delta$ 的 $u\leftrightarrow w$ 对称；`PROVED`）**：$(BL)$ 的泛函 $\Phi$ 在交换 $u$ 与 $w$ 下**不变**（$v$ 固定）。**证明**：五项形
$$\Phi=eZ+C_{uv}b'+C_{vw}b-W(e+a)-Ad$$
在 $u\leftrightarrow w$ 下逐项：$C_{uv}=B+E\leftrightarrow B'+E=C_{vw}$、$b=B(H/g)\leftrightarrow B'(H/g)=b'$（故中间两项互换），而 $A$、$E$、$D$ 三型在 $u\leftrightarrow w$ 下不变故 $Z$、$W=D-E$、$A$、$a,e,d$ 全不变，$eZ$ 与 $-W(e+a)$、$-Ad$ 亦不变；四项之和不变。$\square$
**门**：随机 $61$ 例（$n=5,6,7$，同一 $(H,g)$ 下比较 $(u,v,w)$ 与 $(w,v,u)$）$\Phi$ 全等 **$61/61$**；同批 $40$ 例 $\Delta$ 对 $u\leftrightarrow w$ 全等 **$40/40$**（与 R1862-A 的「$\Delta$ 只有 $u\leftrightarrow w$ 对称」一致）。
**意义**：这条把 R1862-A 的 $\Delta$ 侧对称性**抬到** $(BL)$ 侧，说明 $(BL)$ 的「三终端不对称」只体现在 $v$ 的特殊地位（$(u,v,w)\ne(v,u,w)$），这为统一恒等式的**变量选择**给出约束：恒等式必须对 $v$ 单边、对 $(u,w)$ 对称——与 $\Delta=C_{uv}C_{vw}+ZC_{uw}-2ZC_{uvw}$ 的结构一致。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1901.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1901 本轮差分**：%d 行 / %d B（相对 R1900 后基线 3527 行 / 752179 B）；增量 $=$ §9.8 的 R1901-A（$\Phi$ 的 $u\leftrightarrow w$ 对称 `PROVED`，门 $61/61$）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1901-A)** $\Phi$ 继承 $\Delta$ 的 $u\leftrightarrow w$ 对称（`PROVED`：五项形中间两项互换、其余四项不变；门 $61/61$，同批 $\Delta$ 对称 $40/40$）⟹ 统一恒等式须「对 $v$ 单边、对 $(u,w)$ 对称」。""")
if 'R1901-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1901（$\Phi$ 的 $u\leftrightarrow w$ 对称）**：`PROVED`，门 $61/61$（$\Delta$ 同批 $40/40$）。"""
if 'R1901（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1901-A**：$\Phi$ **继承 $\Delta$ 的 $u\leftrightarrow w$ 对称**（`PROVED`：五项形中间两项 $C_{uv}b\'\leftrightarrow C_{vw}b$ 互换、$eZ/W(e+a)/Ad$ 不变；门 $61/61$，同批 $\Delta$ 对称 $40/40$）⟹ 统一恒等式须「对 $v$ 单边、对 $(u,w)$ 对称」。\n')
if 'R1901-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
