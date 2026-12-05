# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
L = open("随机图去环数.md","rb").read().split(b"\n")
for i in list(range(1489,1498)) + list(range(2000,2008)):
    t = L[i-1].decode("utf-8")
    print("%4d | %s" % (i, t[:110]))
