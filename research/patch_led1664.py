# -*- coding: utf-8 -*-
import io,sys
sys.stdout.reconfigure(encoding='utf-8')
p='research/gen_r1664.py'
L=io.open(p,encoding='utf-8').read().split('\n')
for i,l in enumerate(L):
    if l.startswith('ledger=r"""'):
        k=l.find('corr')
        print(i+1, repr(l[k-30:k+30]), l.count('|'))
        new=l.replace(r"$|\mathrm{corr}|\le1\%$", r"$\vert\mathrm{corr}\vert\le1\%$")
        print('changed', new!=l, new.count('|'))
        L[i]=new
io.open(p,'w',encoding='utf-8',newline='').write('\n'.join(L))
