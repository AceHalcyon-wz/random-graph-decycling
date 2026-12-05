# -*- coding: utf-8 -*-
"""R1619 正文两处数值精修（剖面塌缩诊断）+ 附录行补脚本 + 数据尾补脚本名。"""
P = r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
raw = open(P, "rb").read(); txt = raw.decode("utf-8")
REPL = [
 (r"（$|t|\le0.7$ 处 $(\rho-1)\sqrt n=-1.4$–$-2.1$，$n{=}18$–$30$ 近常数）",
  r"（$|t|\le0.7$ 处 $(\rho-1)\sqrt n=-1.39$–$-2.05$，$n{=}12$–$30$ 的 $10$ 点近常数）"),
 (r"$(\rho-1)\sqrt n$ 对 $t=(r-r^*)/\mathrm{sd}$ 在 $|t|\lesssim1$ 近似常数，但固定 $t$ 的翼部随 $n$ 增长（$t\approx2$：$n{=}21$ 的 $+0.8$ $\to$ $n{=}30$ 的 $+42$）",
  r"中心（$|t|\le0.7$）的 $(\rho-1)\sqrt n$ 近常数，但翼部（$|t|\approx2$–$3$）无 $n$-普适值（$n{=}21$：$+0.8$；$24$：$+6.1$；$27$：$+18.2$；$30$：$+50.2$）"),
 (r"| \`COMPUTATIONALLY_VERIFIED｜research/r1619a_scaling.py\` |",
  r"| \`COMPUTATIONALLY_VERIFIED｜research/r1619a_scaling.py\`、\`r1619b_profile.py\` |"),
 (r"logs/r1618d2_ratio.log\`",
  r"logs/r1618d2_ratio.log + logs/r1619b_profile.log\`"),
]
for old, new in REPL:
    c = txt.count(old)
    assert c == 1, "count=%d for %s" % (c, old[:60])
    txt = txt.replace(old, new)
out = txt.encode("utf-8")
assert out.count(b"\r") == raw.count(b"\r")
open(P, "wb").write(out)
print("patched OK: bytes %d -> %d" % (len(raw), len(out)))
