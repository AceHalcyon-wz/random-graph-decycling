# -*- coding: utf-8 -*-
"""Add the 8000-sample gate to R1828-A and a (R1828 后) note to GAP-95."""
import io, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md')
s = io.open(DOC, encoding='utf-8').read()

old = '**意义**：Kahn 猜想被改写为**单图内**的四连通计数不等式'
assert s.count(old) == 1
new = ('**门（随机）**：$n\\in\\{5,6\\}$、$m\\le9$、$t\\in\\{1,2\\}$ 的 $8000$ 组（图, 三元组）上该单图不等式**零负例**，最小差值恰为 $0$（等号例）。'
       + old)
s = s.replace(old, new)

anchor = '- **GAP-95** — **$(H_2)$ 双图交叉不等式（系数级 Kahn 的孤立核心）**'
assert s.count(anchor) == 1
note = ('**（R1828 后）**：$(H_2)$ 不必作为最终靶——$\\mathrm{Cov}(e,f)=-t^2\\Delta/Z_G^2$ 与 '
        '$\\Delta=C_{uv}C_{vw}+Z_HC_{uw}-2Z_HC_{uvw}$ 给出 **Kahn $k=2$ $\\Longleftrightarrow$ 单图不等式 '
        '$C_{uv}C_{vw}+ZC_{uw}\\ge2ZC_{uvw}$**（R1828-A，三角形与 $n=7$ 例逐位核验、随机 $8000$ 组零负例）。'
        '新靶是**单图四连通计数**，不含边事件、不含两图交叉；$(H_2)$ 的双图形形态保留为等价坐标（R1822-A 的互补型给出其负部 $=A D_h+A_hD$）。')
i = s.find(anchor)
j = s.find('\n', i)
s = s[:j] + note + s[j:]

io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
b = io.open(DOC, 'rb').read()
print('lines', b.count(b'\n') + 1, 'bytes', len(b), 'pipes', b.count(b'|'), 'VT', b.count(bytes([11])))
