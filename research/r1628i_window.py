# r1628i_window.py : thinning on far series + no-go window prediction
import json,glob,math,sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1628h_kappa_d4.json'))
rows.sort(key=lambda r:r['n'])
print('%-3s %5s %9s %9s %9s %8s %8s'%('n','G','q','bino','vp','ovd','vr/vp'))
for r in rows:
    q=r['EXpf']/r['EXraw']; bino=(1-q)/(q*r['EXraw'])
    print('%-3d %5d %9.5f %9.2e %9.5f %8.1f %8.3f'%(r['n'],r['G'],q,bino,r['vp'],r['vp']/bino,r['vr']/r['vp']))
    r['q']=q; r['bino']=bino; r['ovd']=r['vp']/bino
json.dump(rows,open('logs/r1628i_window.json','w'),indent=1)
# extrapolation: vr~n^0.279, vp~n^0.486, v~n^-0.547 fits; platform C_v=1.15*0.2033
vr0=0.1307; n0=51.0; vp0=0.0608; Cv=1.15*0.2033
print()
print('no-go window: vr fixed %.4f, vp=%.4f*(n/51)^0.486, platform v=%.4f/sqrt(n)'%(vr0,vp0,Cv))
print('%5s %9s %9s %9s %9s %9s'%('n','vr','vp','base','v_platform','kappa_req'))
for n in (100,200,300,500,600,700,800,1000,2000):
    vr=vr0; vp=vp0*(n/51.0)**0.486
    base=(math.sqrt(vr)-math.sqrt(vp))**2
    v=Cv/math.sqrt(n)
    kap=(v-base)/(2*math.sqrt(vr*vp))
    print('%5d %9.4f %9.4f %9.5f %9.5f %9.4f'%(n,vr,vp,base,v,kap))
