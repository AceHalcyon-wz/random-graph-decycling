import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

RB = L(r'''**R1915-A（$n=7$ 稀疏档 $\Delta$ 的平方形态普查；COMPUTATIONALLY_VERIFIED）.** 对 $400$ 个 $2$-连通、$n=7$、$m=8$ 的图与全部有序三元组（$uv,vw\notin E$）共 $28\,800$ 例，按“$\Delta=t^a(1+t)^bP^2$（$P\in\mathbb Z[t]$）”逐例作精确判定（先剥 $t$ 与 $(1+t)$ 的幂，再对余式作因式分解并检查全部重数偶且常数项为平方）：单平方形态 $7\,720$ 例（$26.8\%$）、含至少一个平方因子但非单平方形态 $21\,080$ 例（$73.2\%$）、无平方因子 $0$ 例。与 R1898-A（$60$ 例：$12/60$、$60/60$）相容，并把样本扩到 $28\,800$ 例。
读法：统一恒等式必须允许多个平方项（SOS），单平方形态只覆盖约四分之一；“$n=7$、$m=8$ 的 2-连通域内 $\Delta$ 恒含平方因子”是该域的结构读数，不外推。脚本 `research/finiten/n7_square_census.py`。
与旧结论的关系：回应 §10.5 队首动作①（$n=7$ 稀疏档平方形态抽样）；主靶（平方和恒等式）形态不变。

''').strip('\n')
anchor = '## 6 严格下界机器'
assert t.count(anchor) == 1
t = t.replace(anchor, RB + '\n\n' + anchor, 1)

i0 = t.index('最新 R = R1914-A。')
i1 = t.index('\n', i0)
new00 = L(r'''最新 R = R1915-A。主靶不变：$(BL)$ 的 $\Delta\succeq0$（平方和形态）；本弧完成队首动作①：$n=7$、$m=8$ 的 $2$-连通域 $28\,800$ 例普查——单平方形态 $26.8\%$、含平方因子 $100\%$、无平方因子 $0$ 例，故统一恒等式必须取多平方项 SOS。此前：$(BL)$ 在 $K_{3,n}/K_{4,n}$ 闭式齐备、$\Delta$ 侧 $K_{m,n}$（$m=3..6$）指数律、孪生加点单调律及其边界。机检边界：$\Delta\succeq0$ 在 $n\le6$ 穷举 $514\,278$ 例、$n=7$ 2-连通 $m\le9$ 穷举 $3\,447\,780$ 例，$(BL)$ $1\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\ge7$ 且非顶点覆盖 3。状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\theta_{RS}$ 非真值；$d\ge6$ 开。文档统计：{{LNN}} 行 / {{BNN}} B。''')
t = t[:i0] + new00 + t[i1:]

L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
Ln = len(str(L1)); Bn = len(str(B1))
for _ in range(3):
    Bfin = B1 - 7 - 7 + Ln + len(str(Bn))
    if len(str(Bfin)) == len(str(Bn)):
        Bn = Bfin; break
    Bn = Bfin
t = t.replace('{{LNN}}', str(L1)).replace('{{BNN}}', str(Bn))
B2 = len(t.encode('utf-8')); L2 = t.count('\n')
assert B2 == Bn, (B2, Bn)
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L2, 'delta', L2 - orig_lines)
print('bytes', orig_len, '->', B2, 'delta', B2 - orig_len)
print('pipes', t.count('|'))
