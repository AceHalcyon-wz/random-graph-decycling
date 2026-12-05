# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
b = open("随机图去环数.md","rb").read(); L = b.split(b"\n")
print("bytes=%d lines=%d CR=%d" % (len(b), len(L), b.count(b"\r")))
for i,l in enumerate(L,1):
    t = l.decode("utf-8")
    if t.startswith("**R1623（"): print("BODY    line %d len %d | %s" % (i,len(t),t[:100]))
    if t.startswith("| R1623 | (A4)"): print("LEDGER  line %d len %d pipes %d" % (i,len(t),t.count("|")))
    if t.startswith("| R1623 | 见正文"): print("APPENDX line %d len %d | %s" % (i,len(t),t[:120]))
print("total R1623 occurrences:", b.count(b"R1623"))
print("placeholder leftovers:", b.count(b"@@BT@@"))
print("escaped-backtick pairs:", b.count(chr(92).encode()+chr(96).encode()))
print("line 1063 tail:", L[1062].decode("utf-8")[-240:])
rs = [int(m.group(1)) for l in L for m in [re.match(r"\*\*R(\d{4})（", l.decode("utf-8"))] if m]
print("body R count: %d, unique: %d, last 5: %s" % (len(rs), len(set(rs)), rs[-5:]))
