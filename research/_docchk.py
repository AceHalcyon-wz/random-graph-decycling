# -*- coding: utf-8 -*-
import io
BS=chr(92); BT=chr(96)
s=io.open("随机图去环数.md",encoding="utf-8").read()
L=s.split("\n")
print("total lines", len(L))
bad=[i+1 for i,l in enumerate(L) if "@@" in l or (BS+BT) in l]
print("rows with @@ or bs-bt:", bad[:10])
for tag in ["R1533-A","R1537-A","R1541-A","R1541-F","审稿结论（R1541","| R1533 |","| R1541 |","| D-190 |","| D-195 |","| **H-ai** |","| **H-al** |","| GAP-65 |","| GAP-66 |"]:
    idx=[i+1 for i,l in enumerate(L) if tag in l]
    print(tag, "->", idx)
# check new ledger rows pipe counts
for i,l in enumerate(L):
    if l.startswith("| R1533 |") or l.startswith("| R1541 |") or l.startswith("| D-190 |") or l.startswith("| **H-ai** |") or l.startswith("| GAP-65 |"):
        print("pipes", l.count("|"), "len", len(l), l[:60])
print("---- 486-496 ----")
for i in range(485,496): print(i+1, L[i][:150])
