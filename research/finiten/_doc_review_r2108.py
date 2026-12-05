import io, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2108rev.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))

ANCH = '**审稿结论（R2106 弧：D-349/D-350 勘误'
assert t0.count(ANCH) == 1

REV = (r"**审稿结论（R2107--R2108 弧；对象：移动族 v2/v3 与逐桶 Hall）.** "
       r"学术档次：把两森林注入从一条局部引理升级为可机械校验的移动族，并在 $C_5$--$C_7$、$K_{3,3}$、$Q_3$ 两定义域三元组上给出逐桶单射证书"
       r"（累计约 $204\,071$ 桶、约 $1\,027\,269$ 坏对），属技术性推进，仍不足以单独发表。" + "\n\n"
       r"硬伤清单：(1) 证书是计算性的，未给出规范单射的闭式；(2) 残余对的前缀截断只在 $8$ 例上验证，无一般引理；"
       r"(3) Petersen 与 $K_{4,4}$ 未跑；(4) 未证明 Hall 在任何图族上对所有三元组成立；(5) $T_{\rm c}\succeq0$ 仍 `CONJECTURAL`。" + "\n\n"
       r"升档路径：(a) 把单边、整臂、前缀三类移动合成一条规范规则（取最靠近终端的跨分量边或前缀），并证明像集互不相交；"
       r"(b) 用 Hall 增广路定理加该规范规则证匹配满；(c) (a)(b) 完成后 $T_{\rm c}\succeq0$ 升 `PROVED`，MTP 与 $(BL)$ 链即闭合。" + "\n\n")

t = t0.replace(ANCH, REV + ANCH, 1)
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = t.count('\n') + 1, len(t.encode('utf-8'))
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
