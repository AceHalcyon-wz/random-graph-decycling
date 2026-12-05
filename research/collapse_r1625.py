# -*- coding: utf-8 -*-
# collapse_r1625.py : draft (4 blocks, @TOKEN@ placeholders) -> research/r1625_text.txt (single line per block)
import json, re, sys
sys.stdout.reconfigure(encoding="utf-8")
T = json.load(open("logs/r1625_tokens2.json", encoding="utf-8"))
keys = sorted(T, key=len, reverse=True)
txt = open("research/r1625_draft.md", encoding="utf-8").read()
blocks = txt.split("\n@@@\n")
assert len(blocks) == 4, len(blocks)
out = []
for bi, b in enumerate(blocks):
    b = b.replace("@@BT@@", chr(96))
    for k in keys:
        b = b.replace("@" + k + "@", str(T[k]))
    b = re.sub(r"[ \t]*\n[ \t]*", "", b).strip()
    assert "@" not in b, ("leftover placeholder", bi, b[b.index("@"):b.index("@") + 40])
    assert "\n" not in b and "\r" not in b, bi
    assert b.count("$") % 2 == 0, ("unbalanced $", bi, b.count("$"))
    out.append(b)
open("research/r1625_text.txt", "w", encoding="utf-8").write("\n@@@\n".join(out))
for i, b in enumerate(out):
    print("block %d: len %d  head=%s" % (i, len(b), b[:90]))
