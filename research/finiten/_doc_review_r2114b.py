import io, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2114rev.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))

ANCH = '**审稿结论（R2109--R2111 弧；对象：圈族闭式、删缩递推、单边交叉系数 $A_e$）.**'
assert t0.count(ANCH) == 1

Q = chr(8220); QE = chr(8221)
REV = (r"**审稿结论（R2112--R2114 弧；对象：$A_e$ 的判据引理与两个已证族）.** "
       r"学术档次：判据引理把 $A_e=2T_{\rm c}(H/e)$ 化为两支类权和相等的显式条件，随即在叶边与同侧割边两族上给出完整证明，"
       r"使 $T_{\rm c}\succeq0$ 在可剥离族上成为定理；这是本弧第一个非平凡的一般性结论，按期刊标准属技术性推进。" + "\n\n"
       r"硬伤清单：(1) 可剥离族远小于全族：最小度不小于 $2$ 的 $2$-连通核内两类边都不存在；(2) 跨侧割边与度二边已判否（D-354），无第三条现成族；"
       r"(3) $A_e$ 的多元门仍只覆盖小图；(4) 判据的必要性方向未给独立证明，只在数值上核对；"
       r"(5) $A_e\succeq0$ 在核内仍 `CONJECTURAL`，故 P1a 链仍断在这一处。" + "\n\n"
       r"升档路径：(a) 在 $3$-连通核上把 $A_e$ 与 $T_{\rm c}$ 的关系写成两支差的显式二次型，再对其定号；"
       r"(b) 或用 $2$-和与割点分解把核外的 $A_e$ 归约到素块（R1994-A、R2019-A 已有 $\Phi$ 的对应恒等式，可仿造）；"
       r"(c) 完成后 $T_{\rm c}\succeq0$ 升 `PROVED`，MTP 与 $(BL)$ 链闭合。" + "\n\n")

t = t0.replace(ANCH, REV + ANCH, 1)
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = t.count('\n') + 1, len(t.encode('utf-8'))
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
