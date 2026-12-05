# -*- coding: utf-8 -*-
"""表格完整性检查：每个连续表格块的列数是否与块首行一致；并统计 R 编号唯一性。"""
import re, collections
P = r"D:/Users/15272/Desktop/AI4MATH/随机图去环数.md"
lines = open(P, encoding="utf-8", newline="").read().split("\n")
bad = []; blocks = 0; i = 0
def ncol(s):
    s = s.strip()
    if s.startswith("|"): s = s[1:]
    if s.endswith("|"): s = s[:-1]
    return len(s.split("|"))
while i < len(lines):
    if lines[i].startswith("|"):
        j = i
        while j < len(lines) and lines[j].startswith("|"): j += 1
        blocks += 1
        base = ncol(lines[i])
        for k in range(i, j):
            if ncol(lines[k]) != base: bad.append((k+1, ncol(lines[k]), base, lines[k][:80]))
        i = j
    else: i += 1
print("table blocks:", blocks, "| column-count mismatches:", len(bad))
for b in bad[:10]: print("  line %d: %d cols vs %d | %s" % b)
ids = re.findall(r"\*\*(R\d+[A-Za-z-]*)（", "\n".join(lines))
dup = [k for k, v in collections.Counter(ids).items() if v > 1]
print("R-entry headers:", len(ids), "| duplicates:", dup[:5])
