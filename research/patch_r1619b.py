# -*- coding: utf-8 -*-
"""R1619 (iv) 补一句：净值 = 中心亏损 + 翼部正贡献 在 O(n^-1/2) 阶近抵消。"""
P = r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
raw = open(P, "rb").read(); txt = raw.decode("utf-8")
ANCH = "与「LD 展开的 $O(n^{-1/2})$ 前因子阶」一致；"
ADD = ("中心亏损 $\\approx-1.7/\\sqrt n$ 与翼部正贡献在 $O(n^{-1/2})$ 阶近抵消"
       "（$n{=}21$ 三区记账 $-0.247+0.039+0.143+0.109=+0.044\\approx C/\\sqrt{21}=0.046$）"
       "⟹ R1618(iv) 的 $O(1)$ 三区近抵消，其**净值本身**即 $O(n^{-1/2})$；")
assert txt.count(ANCH) == 1, txt.count(ANCH)
txt = txt.replace(ANCH, ANCH + ADD)
out = txt.encode("utf-8")
assert out.count(b"\r") == raw.count(b"\r")
open(P, "wb").write(out)
print("inserted; bytes %d -> %d" % (len(raw), len(out)))
