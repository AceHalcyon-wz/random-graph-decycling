# -*- coding: utf-8 -*-
"""修 R1619 两行的反斜杠+chr(96) 转义；保留 D-271 行（2143）里合法的既有记录。"""
P = r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
BT = chr(96); BAD = chr(92) + BT
raw = open(P, "rb").read(); txt = raw.decode("utf-8")
lines = txt.split("\n"); fixed = 0
for i, ln in enumerate(lines):
    if "R1619" in ln and BAD in ln:
        lines[i] = ln.replace(BAD, BT); fixed += 1
txt2 = "\n".join(lines)
print("lines fixed:", fixed, "| remaining bad:", txt2.count(BAD), "(应为 1，位于 D-271 行)")
assert fixed == 2 and txt2.count(BAD) == 1
assert "\u0060research/r1619a_scaling.py\u0060" in txt2
out = txt2.encode("utf-8")
assert out.count(b"\r") == raw.count(b"\r")
open(P, "wb").write(out)
print("bytes %d -> %d ; lines %d" % (len(raw), len(out), len(lines)))
