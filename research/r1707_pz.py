
import json,sys,numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rows=[r for r in json.load(open('logs/r1705_far_floor.json')) if r['n']<=51]
print(' n    G     mu=EX_pf   K=1+exc   C=vlog   log(mu/2)  bound_g   bound_pt')
tab_g=[]; tab_pt=[]
for r in rows:
    n=r['n']; mu=r['EX_pf']; K=1+r['exc_pf']; C=r['v_log']
    lg=np.log(mu/2.0)
    bg=64*0.0811*K**2/lg**2
    bp=64*C*K**2/lg**2
    tab_g.append(bg); tab_pt.append(bp)
    print('%2d %6d %10.2f %8.4f %8.4f %9.4f %9.4f %9.4f'%(n,r['G'],mu,K,C,lg,bg,bp))
# worst-case constants
Kmax=max(1+r['exc_pf'] for r in rows if r['n']>=18); Cmax=max(r['v_log'] for r in rows if r['n']>=18)
print('\nKmax(n>=18)=%.4f Cmax(n>=18)=%.4f'%(Kmax,Cmax))
print('asymptotic bound 64*Cmax*Kmax^2/(0.176n)^2 = %.2f/n^2'%(64*Cmax*Kmax**2/0.176**2))
print('sum over n>=18 of bound = %.3f'%sum(64*Cmax*Kmax**2/((0.176*k-0.693)**2) for k in range(18,2000)))
# also with per-point constants sum
print('sum of per-point bounds n=18..51 = %.3f'%sum(tab_pt[rows.index(r)] for r in rows if r['n']>=18))
json.dump(dict(tab_g=tab_g,tab_pt=tab_pt,Kmax=Kmax,Cmax=Cmax),open('logs/r1707_pz.json','w'),indent=1)
print('wrote logs/r1707_pz.json')
