# -*- coding: utf-8 -*-
import sys,re
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read().decode('utf-8')
L=raw.split('\n')
# find lines mentioning pi as probability of simple pairing
for i,l in enumerate(L):
    if ('\\pi_n' in l) or ('\\pi=' in l) or ('pi_=' in l) or ('\\mathbb P_{\mathrm{CM}}(\mathrm{simple})' in l):
        print('[%d] %s'%(i+1,l[:600])); print()
