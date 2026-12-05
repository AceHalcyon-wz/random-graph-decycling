# -*- coding: utf-8 -*-
import io
s=io.open("随机图去环数.md",encoding="utf-8").read()
L=s.split("\n")
def region(a,b,name):
    print("==",name)
    for i in range(a-1,b):
        l=L[i]
        print(i+1, "P%d"%l.count("|"), repr(l[:28]))
region(1560,1582,"appendixA new rows")
region(1424,1432,"H table")
region(1321,1326,"GAP rows")
region(1663,1672,"D rows")
