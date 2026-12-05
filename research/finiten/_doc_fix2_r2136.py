# -*- coding: utf-8 -*-
"""Final bookkeeping for R2136: diff marker, GAP-97, D-361 (multiset convention)."""
import io

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
b0 = len(s.encode('utf-8')); n0 = s.count('\n')


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


# 1. diff marker at end of R2136-C
rep(r'（research/finiten）。' + '\n\n## 6 严格下界机器',
    r'（research/finiten）。（Δ行 $+9$，ΔB $+3\,740$）' + '\n\n## 6 严格下界机器', 'diff')

# 2. GAP-97 before 10.4
rep('\n### 10.4 统一障碍\n',
    r'''
GAP-97：桶级 Hall（宽 $\le2$ 的合法搬移族）的纸面证明：五图电池上全过（$C_5$ $37$、$C_6$ $106$、$W_4$ $538$、$K_{3,3}$ $2\,375$、三棱柱 $2\,198$ 个含坏桶，R2136-C）；宽 $1$ 在 $K_{3,3}$ 失败 $17$ 桶、三棱柱失败 $20$ 桶；min-lex 规则在六图上溢出 $0,0,0,1,12,64$ 桶。这是 $T_{\rm c}\succeq0$ 目前唯一的注入型残余。

### 10.4 统一障碍
''', 'gap97')

# 3. D-361 appended to the 11.3 graph/counting line
rep('D-285——逐型差路线判死。',
    r'D-285——逐型差路线判死。D-361——多元单项必须按重数计（$x^Fx^G$ 取 $F+G$，$\alpha_h\in\{0,1,2\}$）；并集口径（`mtpgate_2135` 的 `mul` 取 $A\cup B$）只给并集和的正性，不能逐单项判决，权威重数门为 R2022-A 的 Kronecker 口径与 R2136-A/B。', 'd361')

io.open(P, 'w', encoding='utf-8', newline='').write(s)
b1 = len(s.encode('utf-8')); n1 = s.count('\n')
print('lines', n0, '->', n1, 'delta', n1 - n0)
print('bytes', b0, '->', b1, 'delta', b1 - b0)
