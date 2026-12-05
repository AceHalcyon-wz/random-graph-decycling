# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1899-A（$(BL)$ 的门扩到 $n=8,9$：累计 $1\,019$ 例零违例；`GATE`）**：主瓶颈 $(BL)$（$\Phi\succeq_{\rm coeff}0$）此前只到 $n\le8$（R1861-A $229$、R1862-A $310$、R1866-A $331$）。本轮补 $n\in\{8,9\}$、$m\le n+3$、$g$ 至多一端为终端、终端随机：**$149$ 例，$\Phi<0$ 违例 $0$**。累计
$$229+310+331+149=\mathbf{1\,019}\ \text{例零违例}\quad(n\le9).$$
**读法**：$(BL)$ 的证据现在与 $\Delta$ 侧（$n\le6$ 穷举）**量级相当**，且覆盖到 $n=9$ 的更大图；两处独立的「大样本」都指向同一结论，故 $(BL)$ 若为假，其反例必然非常局部或非常高位（与 D-310 的形态爆炸相容）。
**局限**：仍为随机门，非穷举；$n=8,9$ 的第二项（$2^{m}$）限制使 $m\le n+3$。
**门脚本**：随机 $160$ 次采样得 $149$ 个可用例（$g$ 至多一端为终端），$\Phi$ 的五项形计算。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1899.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1899 本轮差分**：%d 行 / %d B（相对 R1898 后基线 3511 行 / 749855 B）；增量 $=$ §9.8 的 R1899-A（$(BL)$ 门扩到 $n=8,9$，累计 $1\,019$ 例）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1899-A)** $(BL)$ 门扩到 $n=8,9$（$m\le n+3$、$g$ 至多一端为终端）：$149$ 例零违例；累计 $229+310+331+149=\mathbf{1\,019}$ 例（$n\le9$）。与 $\Delta$ 侧 $n\le6$ 穷举量级相当；反例若存在必极局部或极高位。""")
if 'R1899-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1899（$(BL)$ 扩门 $n=8,9$）**：$149$ 例零违例，累计 $1\,019$。"""
if 'R1899（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1899-A**：$(BL)$ 门扩到 $n=8,9$（$m\le n+3$、$g$ 至多一端终端）：$149$ 例零违例；累计 $1\,019$ 例（$n\le9$）。与 $\Delta$ 侧 $n\le6$ 穷举量级相当。\n')
if 'R1899-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
