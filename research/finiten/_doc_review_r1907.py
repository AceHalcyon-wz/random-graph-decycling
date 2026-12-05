import io
BS = chr(92)
def L(s): return s.replace('@B@', BS)
p = '随机图去环数.md'
t = io.open(p, 'r', encoding='utf-8', newline='').read()
orig_len = len(t.encode('utf-8')); orig_lines = t.count('\n')

anchor = '## 12 当前状态、依赖地图与下一步'
assert t.count(anchor) == 1

REV = L(r'''**R1907 对抗审查（顶点覆盖 3 闭式）.**
档次：新无穷族（$K_{3,n}$ 全 $n$ 与全部“终端即顶点覆盖”的简单图）在全 $t$ 上的系数级 Kahn，属可发表增量，但不是 P1a 推进（该族离 ER 2-核很远）。证明三段（5 态划分转移、$\lambda I+N$ 且 $N^3=0$ 与两两交换、乘积二阶展开）每段均可逐行复核，并已由 $122$ 例子集枚举与一般 $a,b,c,d$ 的 sympy 恒等式双重钉死；退化情形（$d=0$ 或 $n_p=0$）的幂次相消单独核验。
硬伤：① 范围限制“终端构成大小 3 的顶点覆盖”，不含一般 3-连通图；② $k\ge4$ 只有 $40/40$ 数值，无闭式；③ $K_{3,n}$ 森林测度闭式的文献先例只做了“本次检索未发现”级核查（查询词 = arboreal gas negative correlation Kahn conjecture forest measure proof；arboreal gas three point function inequality forest partition function）；④ 与 $(BL)$（$\Phi$）无直接接口，故不改变主靶状态。
升档路径：① $k=4$（$\mathrm{Bell}(4)=15$ 态）先用数值给闭式猜想再证；② 把转移矩阵法用于 $(H_2)$ 与 $\Phi$ 的两图版本；③ 定向检索后再决定是否主张 $K_{3,n}$ 闭式的优先权。

''')
t = t.replace(anchor, REV + anchor, 1)
L1 = t.count('\n'); B1 = len(t.encode('utf-8'))
old_stats = '文档统计：1587 行 / 466635 B。'
assert t.count(old_stats) == 1
t = t.replace(old_stats, '文档统计：' + str(L1) + ' 行 / ' + str(B1) + ' B。', 1)
L2 = t.count('\n'); B2 = len(t.encode('utf-8'))
io.open(p, 'w', encoding='utf-8', newline='\n').write(t)
print('lines', orig_lines, '->', L2, 'delta', L2 - orig_lines)
print('bytes', orig_len, '->', B2, 'delta', B2 - orig_len)
print('stats line:', it if False else str(L2) + ' / ' + str(B2))
