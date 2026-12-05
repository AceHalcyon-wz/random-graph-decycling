import io, shutil
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2116rev.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
ANCH = '**审稿结论（R2112--R2114 弧；对象：$A_e$ 的判据引理与两个已证族）.**'
assert t0.count(ANCH) == 1
REV = (r"**审稿结论（R2115--R2116 弧；对象：割点分解定理与 D-355 自我勘误）.** "
       r"学术档次：割点分解定理把三类边的 $A_e$ 统一成一条乘积式，是干净的局部化结果；D-355 的自我勘误（四形等于连接形、D-350 撤回）"
       r"恢复了 MTP 靶与 $T_{\rm c}$ 的同一性，避免沿错误中间式继续推导。二者合并属技术性推进，勘误本身降低而非提高可发表性。" + "\n\n"
       r"硬伤清单：(1) $T_{\rm c}\succeq0$ 未证，D-355 后靶未变；(2) $A_e\succeq2T_{\rm c}(H/e)$ 判否（$313/741$ 例含负系数），"
       r"故叶型乘积式不能推广到核内；(3) 割点分解只覆盖终端无关块；(4) 分离事件读法 $Z_{u\nsim v}Z_{v\nsim w}\succeq Z_5Z$ 尚无独立证明路线；"
       r"(5) 本弧出现两次勘误（D-350 撤回），此后每个代数中间式须与两个独立引擎逐项对齐。" + "\n\n"
       r"升档路径：(a) 用分离事件读法写剪断 $v$--$w$ 路的桶级单射（对偶臂搬移）并证匹配满；"
       r"(b) 若失败，按 §12.6 丙路径收束并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。" + "\n\n")
t = t0.replace(ANCH, REV + ANCH, 1)
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = t.count('\n') + 1, len(t.encode('utf-8'))
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
