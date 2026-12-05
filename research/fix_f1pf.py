# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
p = 'research/r1624_text.txt'
t = open(p, encoding='utf-8').read()
i = t.find('\\mathbb EX_{' + chr(92) + 'mathrm{pf}}=')
print('anchor idx', i)
print(repr(t[i:i+120]))
old = chr(92) + 'mathbb EX_{' + chr(92) + 'mathrm{pf}}=/0.962'
assert t.count(old) == 1, ('count', t.count(old))
t = t.replace(old, chr(92) + 'mathbb EX_{' + chr(92) + 'mathrm{pf}}=0.962')
open(p, 'w', encoding='utf-8', newline='').write(t)
print('fixed')
