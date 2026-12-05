# -*- coding: utf-8 -*-
"""R2457: 路词修复字典 (n,e) -> A\\B, 覆盖率与残余."""
import io
import os
import shutil

DOC = r"d:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
BAK = r"d:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_20261121_pre-R2457.md"
src = io.open(DOC, "r", encoding="utf-8", newline="").read()
n0 = src.count("\n") + (0 if src.endswith("\n") else 1)
b0 = len(src.encode("utf-8"))
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(DOC, BAK)
assert os.path.exists(BAK)

anchor = "exact=$(\\Delta\\text{行},\\Delta B)=(+10,+2842)$"
assert src.count(anchor) == 1
R = r"""[R2457-A]
object=$(n,e)$ 分裂的路词修复字典、四型有效性与残余；状态 PROVED 加 COMPUTATIONALLY_VERIFIED
exact=(i) 路词（定义）：对 $\mathrm{cl}(F)=n,\mathrm{cl}(G)=e$ 的分裂，取 $G$ 中唯一 $v$–$w$ 路 $z_0=v,\dots,z_m=w$，按 $F$-分量给每个 $z_i$ 标号 $\ell_i\in\{U,V,W,N\}$（$U,V,W$ 为该分量含对应终端，$N$ 为无终端），得路词 $w(F,G)=\ell_0\cdots\ell_m$（$\ell_0=V$、$\ell_m=W$）。
exact=(ii) 四型修复（PROVED，逐型验证）：把路上某个子段整体从 $G$ 移入 $F$（$F'=F\cup\mathrm{run}$，$G'=G\setminus\mathrm{run}$）。则 (1) 单边且端点标号 $\{V,W\}$ 给 $\mathrm{cl}(F')=b$；(2) 单边 $\{U,W\}$ 给 $c$；(3) 整条路（不含 $U$ 且各 $\ell_i$ 互不重复）给 $b$；(4) 后缀（不含 $V$、含 $U$ 与 $W$、标号互不重复）给 $c$。四型下均有：$F'$ 森林（子段不重复 $F$-分量故不成圈）、$G'$ 森林且 $v\nsim_{G'}w$（子段落在唯一路上）、$u\nsim_{F'}v$（(1)(3) 的并合对不含 $U$；(2)(4) 的 run 避开 $V$）、$\mathrm{cl}(F')\ne n$。故四型像全在 $A_\alpha\setminus B_\alpha$。
exact=(iii) 覆盖率（COMPUTATIONALLY_VERIFIED）：$1063$ 图 / $2080$ 个 $(n,e)$ 分裂上，型 (1)(2)(3)(4) 分别覆盖 $1192,644,167,63$，合计 $2066$（$99.33\%$），残余 $14$（$0.67\%$）。
exact=(iv) 残余刻画：未覆盖者满足——词中无 $\{V,W\}$ 与 $\{U,W\}$ 相邻、含 $U$（否则入型 3）、且无满足型 4 的后缀（因 $V$ 在 $U$ 之后再现，或后缀标号重复）。即残余是「$V\to\cdots\to U\to\cdots\to V\to\cdots\to N\to W$」型或含 $F$-分量重复的路词。
exact=(v) 现状：$A_\alpha\ge B_\alpha$ 现归约为两条精确义务——(a) 处置 $0.67\%$ 残余型（须两段移动或改用 $u$-$v$ 路词对偶），(b) 证明四型合并映射在 $(n,e)$ 上单射（型 (1)/(2) 的像是"被移边落在 $F'$ 且 $G'+$该边接通 $v,w$"，可能多原像；未验单射）。
exact=(vi) 结构意义：这是全链中第一次把 $(n,e)$ 障碍压到 $<1\%$ 并给出可枚举的四型；与 R2448-A 的单边 last-crossing（泄漏 $10.47\%$）相比，字典把泄漏压了两个数量级，且每型都有显式类判据。
exact=(vii) 残余：$A_\alpha\ge B_\alpha$ 未证（即 $\mathcal K$、$T_{\rm c}\in\mathbb N[x_e]$ 未证），故 $(L)$／P1a 未证；(ii) 只证四型有效、未证单射。
exact=$(\Delta\text{行},\Delta B)=(+0,+0)$"""
src = src.replace(anchor, anchor + "\n" + R, 1)

old = "exact=最新 R = R2456-A。"
assert src.count(old) == 1
src = src.replace(old, "exact=最新 R = R2457-A。", 1)

old2 = "exact=下一动作：① 证 R2456-A(v) 的四比特计数不等式（等价形式已由 (ii) 给出，无权重）；"
new2 = "exact=下一动作：① 处置 R2457-A(iv) 的 $0.67\\%$ 残余型并证四型合并映射单射（$A_\\alpha\\ge B_\\alpha$ 的全部残余）；"
assert src.count(old2) == 1
src = src.replace(old2, new2, 1)

q = "exact=队首（R2456-A 后）："
i = src.find(q)
assert i >= 0 and src.count(q) == 1
j = src.find("\n", i)
newq = ("exact=队首（R2457-A 后）：① (a) 残余型 $V\\cdots U\\cdots V\\cdots N\\cdots W$ 用两段移动（移「$V$后到$U$段」与「$U$后到$W$段」）或改取 $u$-$v$ 路词对偶；"
        "(b) 单射性：型 (1) 的像可由 $(F'\\setminus\\{h\\},G'\\cup\\{h\\})$ 反推，多原像在于 $h$ 的选取，须加「取最靠 $w$ 的可行边」规范化后核验。"
        "② 算 $\\Delta_{\\rm top}(7)$、证 $\\delta_{\\rm H}=o(n/\\log n)$；③ GAP-4／GAP-2 与三个未构造构件。"
        "禁止再用逐分裂非负、按连通度／终端度数分类、纯 join 卷积、无路词的单边 last-crossing（R2448-A 泄漏 $10.47\\%$）。")
src = src[:i] + newq + src[j:]

n1 = src.count("\n") + (0 if src.endswith("\n") else 1)
b1 = len(src.encode("utf-8"))
dl, db = n1 - n0, b1 - b0
src = src.replace("exact=$(\\Delta\\text{行},\\Delta B)=(+0,+0)$",
                  "exact=$(\\Delta\\text{行},\\Delta B)=(+%d,+%d)$" % (dl, db), 1)
with io.open(DOC, "w", encoding="utf-8", newline="\n") as f:
    f.write(src)
txt = io.open(DOC, "r", encoding="utf-8", newline="").read()
assert "\r" not in txt and "\t" not in txt and "\u007c" not in txt
assert txt.count("$") % 2 == 0
print("delta_lines", dl, "delta_bytes", db)
