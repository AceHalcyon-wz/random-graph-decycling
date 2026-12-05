
import re
p='research/r1627c_modeanalysis.py'
s=open(p,encoding='utf-8').read()
bad=[l for l in s.split('\n') if l.strip().startswith("print('%2s %3s")][0]
new="    print(' '.join(['%2s'%'d','%3s'%'n','%6s'%'G','%10s'%'EX_raw','%9s'%'exc_pf','%9s'%'sd_log','%8s'%'a','%9s'%'a_se','%8s'%'R2','%7s'%'T3var','%7s'%'T3sh','%8s'%'exc_T3','%8s'%'Cpf','%9s'%'a*n^.25']))"
s=s.replace(bad,new)
open(p,'w',encoding='utf-8').write(s)
print('patched')
