# -*- coding: utf-8 -*-
"""Append D-364 to §11.2."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_D364.md')
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')

old = 'D-363（R2159-A）：R2139-A 的“任意 $A\\subseteq P_{mv}$”须改为“$A\\ne\\varnothing$”；$A=\\varnothing$ 给类 $5$ 而非 $uw$（$m=v$ 的 $u$-臂版同理）。'
assert s.count(old) == 1
add = ('D-364（R2160 自查）：逐桶系数必须按有序类对计权（$ab,ac,bc,c^2,cn,ne$ 的次序）；'
       '把类对取无序键会同时给 $(1,5)$ 与 $(5,1)$ 记 $-1$、并给 $(uw,uw)$ 重复计权，'
       'W4 上因此伪出 $147$ 个负桶（最小 $-12$）；改回有序权后负桶 $0$、紧桶 $2\\,852/3\\,001$，'
       '且与 R2136-B 的无序表逐桶等价（$\\{uv,vw\\}$ 权 $1$、$\\{uw,uw\\}$ 相异权 $2$、$\\{1,5\\}$ 权 $-1$）。')
s = s.replace(old, old + add, 1)
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d' % (n1 - n0, l1 - l0, s.count('|')))
