# -*- coding: utf-8 -*-
import shutil, time
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
ts = time.strftime('%Y%m%d_%H%M%S')
shutil.copy2(P, r'D:\Users\15272\Desktop\AI4MATH\logs\backups\随机图去环数.' + ts + '.md')
b = open(P, 'rb').read(); assert b[:3] == b'# \xe9' and b.count(b'\r\n') == 0
lines = b.decode('utf-8').split('\n'); n0, L0 = len(lines), len(b)
app1 = "（R1618(iv) 技术更正：$300$ 图/点高精度读数 ratio$=1.0445$–$1.0591$（$n{=}12..24$）、$n{=}30$ 仍 $1.0387$ ⟹ 本句箭头应读作「ratio 有界 $\\le1.06$」，非「趋于 $1$」）"; app2 = "（R1618 收窄：主载体 $=$ 简单图 $e_1{=}e_2{=}k$ 的联合 LDP（四块计数矩阵 $+$ 无双边条件）$+$ 有界结构调制 $\\rho_u$，见 R1618(vi)）"; row = "| R1618 | 见正文（饱和律 $+$ 通道定位 $+$ 配对模型精确式） | `COMPUTATIONALLY_VERIFIED｜research/r1618g_edgechan.py` |"
i_ratio = next(i for i,l in enumerate(lines) if l.startswith('- **归约定理 R806-A**'))
i_hard = next(i for i,l in enumerate(lines) if l.startswith('- **剩余硬步**'))
i_app = next(i for i,l in enumerate(lines) if l.startswith('| R1617 | 见正文'))
assert i_ratio == 1060 and i_hard == 1062 and i_app == 1988, (i_ratio, i_hard, i_app)
assert 'ratio_pf' in lines[i_ratio] and '(A4) 完整二阶矩不等式' in lines[i_hard]
ops = [(i_app+1, row), (i_hard, None), (i_ratio, None)]
lines[i_app+1:i_app+1] = [row]
lines[i_hard] = lines[i_hard] + app2
lines[i_ratio] = lines[i_ratio] + app1
out = '\n'.join(lines)
open(P, 'wb').write(out.encode('utf-8'))
b2 = open(P, 'rb').read()
print('lines', n0, '->', len(out.split('\n')), 'bytes', L0, '->', len(b2))
print('app rows', out.count('| R1618 |'), 'R1618 total', out.count('R1618'))
for i,l in enumerate(out.split('\n')):
    if l.startswith('| R1618 |') or (i in (1060,1063) ):
        print('line', i+1, 'len', len(l))
