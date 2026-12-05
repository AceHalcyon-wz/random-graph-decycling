import io, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2111rev.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))

ANCH = '**审稿结论（R2107--R2108 弧；对象：移动族 v2/v3 与逐桶 Hall）.**'
assert t0.count(ANCH) == 1

REV = (r"**审稿结论（R2109--R2111 弧；对象：圈族闭式、删缩递推、单边交叉系数 $A_e$）.** "
       r"学术档次：三条结果——圈族闭式（可对任意 $n$ 求值）、删缩递推把桶级不等式归约到单边交叉系数、$A_e$ 的两副本语义——"
       r"都是干净的恒等式型结果，其中“归约到单边”是实质收窄（把两独立副本的匹配问题换成一条边的两支）；按期刊标准仍属技术性推进。" + "\n\n"
       r"硬伤清单：(1) $A_e\succeq0$ 未证；(2) 圈族只在 $n\le30$ 上验证，未给一般乘积式；(3) D-352 表明注入路线对 $A_e$ 终止，"
       r"而本弧未给出替代工具；(4) $A_e$ 门只覆盖 $514$ 例小图与随机样本，$Q_3$/$Petersen$ 未全量；(5) 递推的归纳基（无边图）平凡，但归纳步必须对**每个**图取到一条满足 $A_e\succeq0$ 的边，此点未单列。" + "\n\n"
       r"升档路径：(a) 证 $A_e$ 对某类边（叶子边、割边、度二边）恒非负，配合 R2024-A 的 3-连通归约把一般图收掉；"
       r"(b) 或用 (i) 的成对结构写显式恒等式 $A_e=2X+Y$ 且 $X,Y\succeq0$；(c) 完成后 $T_{\rm c}\succeq0$ 升 `PROVED`，MTP 与 $(BL)$ 链闭合。" + "\n\n")


t = t0.replace(ANCH, REV + ANCH, 1)
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = t.count('\n') + 1, len(t.encode('utf-8'))
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
