# -*- coding: utf-8 -*-
"""Small fixes after the R2136 update: stray comma, double-backslash vert, apices, and the
0.0 note that the old per-bucket certificate readings were taken on the wrong form."""
import io

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
b0 = len(s.encode('utf-8')); n0 = s.count('\n')


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep(r'$C_5,C_6,C_7,W_4,K_{3,3,}$ 三棱柱 $=0,0,0,1,12,64$',
    r'$C_5,C_6,C_7,W_4,K_{3,3}$, 三棱柱 $=0,0,0,1,12,64$', 'comma1')
rep(r'$C_5,C_6,C_7,W_4,K_{3,3},$ 三棱柱六图上 $0$ 例',
    r'$C_5,C_6,C_7,W_4,K_{3,3}$, 三棱柱六图上 $0$ 例', 'comma2')
rep(r'$\\vert A\\vert=2$', r'$\vert A\vert=2$', 'vert', n=2)
rep("GOOD''/BAD'' 及其读数", 'GOOD-BAD 类集及其读数', 'apex')

rep(r'旧口径下“$Q_3$ 宽度 $1$ 失败 $31$ 桶',
    r'勘误（R2136-A）：R2107-A/R2108-A/R2121-A/R2122-A 的逐桶读数均在 $-Z_5Z$ 错式上取得，由 R2136-C 的真式重算取代（$C_5$ $37$、$C_6$ $106$、$W_4$ $538$、$K_{3,3}$ $2\,375$、三棱柱 $2\,198$ 个含坏桶在宽 $2$ 下全通过）。旧口径下“$Q_3$ 宽度 $1$ 失败 $31$ 桶', '019')

io.open(P, 'w', encoding='utf-8', newline='').write(s)
b1 = len(s.encode('utf-8')); n1 = s.count('\n')
print('lines', n0, '->', n1, 'delta', n1 - n0)
print('bytes', b0, '->', b1, 'delta', b1 - b0)
