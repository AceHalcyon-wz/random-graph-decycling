
import sys
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/gen_r1650.py',encoding='utf-8').read().split('blocks=[body,ledger,appendix,append]')[0]
g={}; exec(compile(src,'g','exec'),g)
for k in ('ledger','appendix'):
    s=g[k]; print('===',k,s.count('|'))
    for i,ch in enumerate(s):
        if ch=='|': print('  ',i,repr(s[max(0,i-50):i+30]))
