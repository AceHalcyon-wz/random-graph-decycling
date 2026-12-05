# -*- coding: utf-8 -*-
import io
p="随机图去环数.md"
s=io.open(p,encoding="utf-8").read()
L=s.split("\n")
odd=[i+1 for i in range(485,545) if L[i].count("$")%2==1]
print("odd-dollar lines in new block:", odd)
for i in odd: print(i, repr(L[i-1][:80]), "|next|", repr(L[i][:60]))
