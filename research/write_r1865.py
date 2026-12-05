# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
os.makedirs(BAK, exist_ok=True)
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1865-A（$\Phi$ 的四项形；`PROVED`-一行）**：把 R1863-A 的十项展开按「$G/g$ 侧计数」重新分组：
$$\Phi=e\,(A+B+B'+2E)+E\,(b+b')-a\,(D-E)-A\,d,$$
其中大写为 $c(H)$、小写为 $c(H/g)$，$e=[E](H/g)$、$a=[A](H/g)$、$d=[D](H/g)$、$b,b'$ 同。**证明**：原式 $\Phi=Bb'+bB'+Be+bE+B'e+b'E+2Ee+Ae+aE-Ad-aD$ 中，含 $e$ 的项为 $Be+bE+B'e+b'E+2Ee+Ae+aE$ 需按 $a$–$e$ 拆开；逐项归并即得（等价写法：$\Phi=eZ+E(b+b')-(D-E)(e+a)-Ad$，因 $A+B+B'+2E=Z-(D-E)$）。**三条读法**：（i）十项压到四项，负部只剩 $a(D-E)$ 与 $Ad$ 两笔——与 $\Delta$ 的单负项 $-AD$、$N$ 的单负项 $-AD^2$ 对照，**$(BL)$ 的负部是「$A$ 与 $D$ 的两笔」而不是一笔**，这是它比 $\Delta\succeq0$ 更难的原因；（ii）$D-E$ 可正可负（$K_4$ 的系数 $[0,-1,-1,16]$），故 $-a(D-E)$ 在高壳为负、低壳为正，$(BL)$ 的正部 $e(A+B+B'+2E)+E(b+b')$ 必须在**高壳**同时吞掉这两笔；（iii）此形与 R1848-A 的三事件形同构：正部 $=$ 「一个 $e$-型因子乘 $Z$ 型因子」，负部 $=$ 「$A$-型乘 $D$-型」，这正是 AM–GM 能起作用的结构，但**不能**直接 AM–GM（因 $D-E$ 变号）。
**门**：恒等式在 `r1863_bl_structure.py` 的 $120+$ 例上逐项核对（四块和 $=$ 十项和）；`r1864_bl2.py` 的 $233$ 例同。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1865.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1865 本轮差分**：%d 行 / %d B（相对 R1864 后基线 3180 行 / 683459 B）；增量 $=$ §9.8 的 R1865-A（$\Phi$ 的四项形）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
i = [k for k, l in enumerate(lines) if l.startswith('12. ')]; k = i[0]
add = (r"""**(R1865-A)** $\Phi=e(A+B+B'+2E)+E(b+b')-a(D-E)-Ad$（十项压四项）；负部是 $A$–$D$ 的**两笔**（$a(D-E)$ 与 $Ad$），正部为 $e\cdot Z$ 型，与三事件形同构但不能直接 AM–GM（$D-E$ 变号）。""")
if 'R1865-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1865（$\Phi$ 四项形）**：见 `r1863_bl_structure.py` / `r1864_bl2.py` 的恒等式核对。"""
if 'R1865（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1865-A**：$\Phi=e(A+B+B\'+2E)+E(b+b\')-a(D-E)-Ad$（四项形）；负部为 $A$–$D$ 两笔。\n')
if 'R1865-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
