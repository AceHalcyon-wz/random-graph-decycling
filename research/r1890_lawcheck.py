
import re, sys, math
sys.stdout.reconfigure(encoding='utf-8')
KAP = 0.7396687797971597
def consts(d):
    c = math.sqrt(2*(d-2)/(d-1)); h1 = -c*(d-3)/(3*(d-2))
    P = (0.375 - KAP**2/2)*c*h1; Q = 0.375*c*c
    return dict(c=c,h1=h1,B1=P,B2=2*P-2*Q,B3=3*P-6*Q,B4=4*P-12*Q,cA=P-Q/2,Bvar=P-2.5*Q-(KAP*c)**2,kc=KAP*c)
def law_EL(d,k):
    K=consts(d); t=1/math.sqrt(k); return 0.5+K['kc']*t/2+K['B1']*t*t/2
def law_ED(d,k):
    K=consts(d); t=1/math.sqrt(k); return 0.25+K['kc']*t/2+K['B2']*t*t/4
def law_var(d,k):
    K=consts(d); t=1/math.sqrt(k); return 0.75+K['kc']*t+K['Bvar']*t*t
def law_lam(d,k):
    K=consts(d); t=1/math.sqrt(k); return 0.75+K['kc']*t+K['cA']*t*t
pat=re.compile(r'd=(\d) k=\s*(\d+) EL=([0-9.]+) ED=([0-9.]+) var=([0-9.]+)')
rows={}
for line in open('logs/r1873.log'):
    m=pat.search(line)
    if m:
        d=int(m.group(1)); k=int(m.group(2))
        rows.setdefault(d,[]).append((k,float(m.group(3)),float(m.group(4)),float(m.group(5))))
print('parsed', {d:len(v) for d,v in rows.items()})
for d in sorted(rows):
    print('--- d=%d'%d)
    for (k,EL,ED,var) in rows[d]:
        if k<40: continue
        print('k=%4d dEL=%+.2e dED=%+.2e dVAR=%+.2e dLAM=%+.2e | (dEL)sqrtk=%+.6f (dED)sqrtk=%+.6f (dVAR)sqrtk=%+.6f'%(
            k, EL-law_EL(d,k), ED-law_ED(d,k), var-law_var(d,k), (EL+ED)-law_lam(d,k),
            (EL-law_EL(d,k))*math.sqrt(k),(ED-law_ED(d,k))*math.sqrt(k),(var-law_var(d,k))*math.sqrt(k)))
print()
for d in (3,4,5,6):
    K=consts(d)
    print('d=%d kc=%.9f h1=%.9f cA=%.9f Bvar=%.9f B1=%.9f B2=%.9f B3=%.9f B4=%.9f'%(d,K['kc'],K['h1'],K['cA'],K['Bvar'],K['B1'],K['B2'],K['B3'],K['B4']))
