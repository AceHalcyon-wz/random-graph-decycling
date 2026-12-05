# -*- coding: utf-8 -*-
"""R1543-A: 把 R 重新组合成 '全正项 + (−b*Z4)' 的形式；并检验 PQ >= b*Z4 系数级。"""
import sympy as sp
b,a1,a2,P,Q,R4=sp.symbols('b a1 a2 P Q R4')
A=b+a1+a2; Z=A+P+Q+R4; X=a1-a2
ZnotX=P+A; ZnotY=Q+A
N=ZnotX*ZnotY-Z*b
R=N-X**2
cand=P*Q+(P+Q+b)*(a1+a2)+4*a1*a2-b*R4
print("sympy identity R == cand :", sp.simplify(sp.expand(R-cand))==0)
print("expanded R:",sp.expand(R))
