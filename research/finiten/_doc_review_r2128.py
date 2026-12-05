import io, shutil
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2128rev.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
ANCH = '**审稿结论（R2117--R2122 弧；对象：分离坐标、规范对偶搬移、贪心深度阶梯）.**'
assert t0.count(ANCH) == 1
REV = (r"**审稿结论（R2123--R2128 弧；对象：深度判否、$\theta$ 乘积式、零点定理）.** "
       r"学术档次：零点定理（$v$ 分离 $u,w\Rightarrow T_{\rm c}\equiv0$）是本弧第一个短证明的真定理，且与 R1994-A 的 $\Phi\equiv0$ 对应；"
       r"配合圈族闭式与 $\theta$ 乘积式，$T_{\rm c}$ 在五类族上已成定理。按期刊标准：单个恒等式型定理不足以支撑 P1a，但它是链条上少见的无条件结论。" + "\n\n"
       r"硬伤清单：(1) 零点定理只覆盖'有单点分离'的配置，2-连通核仍空；(2) $\theta$ 乘积式只对固定终端配置验证，未证一般式；"
       r"(3) 深度阶梯无上界（D-357 已排除拥挤度界）；(4) 树上的闭式 $[t(1+t)]^{d(u,w)}Z(C_{d(v,w)})^{2}$ 只在 $L\le7$ 验证；"
       r"(5) 全部正面结果仍是小图或单族，未触及稠密 3-连通核。" + "\n\n"
       r"升档路径：(a) 把零点定理推广到 2-分离（$x,y$ 割对）：若 $T_{\rm c}$ 在 2-和下有乘积律，则核以外的所有情形可归约到素块；"
       r"(b) 在素块上寻找 $\theta$ 型乘积式的统一形式；(c) 完成后 $T_{\rm c}\succeq0$ 升 `PROVED`，MTP 与 $(BL)$ 链闭合。" + "\n\n")
t = t0.replace(ANCH, REV + ANCH, 1)
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
print('OK', L0, '->', t.count('\n')+1, 'lines;', B0, '->', len(t.encode('utf-8')), 'B')
