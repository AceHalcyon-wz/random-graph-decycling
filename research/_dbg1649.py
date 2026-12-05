
import sys,importlib.util
sys.stdout.reconfigure(encoding='utf-8')
src=open('research/gen_r1649.py',encoding='utf-8').read().split('blocks=[body,ledger,appendix,append]')[0]
g={}
exec(compile(src,'g','exec'),g)
for k in ('ledger','appendix'):
    s=g[k]
    print('===',k,'pipes',s.count('|'))
    for i,ch in enumerate(s):
        if ch=='|': print('  at',i,repr(s[max(0,i-45):i+25]))
