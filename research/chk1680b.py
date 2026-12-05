# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
L=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read().decode('utf-8').split('\n')
cand=[(i+1,l) for i,l in enumerate(L) if re.match(r'^\*\*R\d',l)]
print('lines starting **R<digits>:',len(cand))
bad=[(i,l[:60]) for i,l in cand if not re.match(r'^\*\*R\d+（',l)]
print('without full-width paren:',len(bad))
for i,s in bad: print(i,s)
# also count ascii-paren variant
alt=[(i,l[:80]) for i,l in cand if re.match(r'^\*\*R\d+\(',l)]
print('ascii paren:',alt[:5])
