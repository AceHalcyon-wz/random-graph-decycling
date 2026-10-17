# -*- coding: utf-8 -*-
r"""回归门：检测「字面双反斜杠」缺陷（**行内** $...$ 中的 `\\` 会被 LaTeX 渲染成换行、公式破碎）。

合法情形：① 含 `$$`（单行或跨行 display math）的行；② \begin{...}/\end{...} 环境内；
③ 行内反引号文本；④ 跨行 `$$` 块内的全部行。
修正记录（R1223）：旧版仅按 `$$` 奇偶切换标记跨行块，漏掉"单行完整 `$$...$$`"，对
R1223 的 `\substack{...\\ \neg ...}` 误报；本版对**任何含 `$$` 的行**一律跳过。
用法：python tools/check_latex_backslash.py  （退出码 1 = 有缺陷）
"""
import io, sys

P = r"D:\Users\15272\Desktop\AI4MATH\随机图去环数.md"
DB = chr(92) + chr(92)
L = io.open(P, encoding="utf-8").read().split("\n")

bad, in_disp = [], False
for i, s in enumerate(L):
    opened = s.count("$$")
    if in_disp:                        # 跨行 $$ 块内：合法
        if opened % 2 == 1:
            in_disp = False
        continue
    if opened % 2 == 1:                # 本行开启跨行 $$ 块
        in_disp = True
        continue
    if "$$" in s:                      # 单行完整 display math：合法
        continue
    if "\\begin{" in s or "\\end{" in s:
        continue
    seg, tick = "", False              # 剥掉反引号段
    for ch in s:
        if ch == "`":
            tick = not tick
            continue
        if not tick:
            seg += ch
    if DB in seg:
        bad.append(i + 1)

print(f"inline-math `\\\\` 缺陷行数 = {len(bad)}: {bad}")
sys.exit(1 if bad else 0)
