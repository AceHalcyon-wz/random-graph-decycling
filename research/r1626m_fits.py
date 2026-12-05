
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
D=json.load(open('logs/r1626f_pfdec.json'))
d4=D['4']; d3=D['3']
def wmean(x,se):
    w=[1/s**2 for s in se]; return sum(a*b for a,b in zip(w,x))/sum(w), 1/math.sqrt(sum(w))
def chi(x,se,m): return sum(((a-m)/s)**2 for a,s in zip(x,se))
x=[r['e_pf'] for r in d3]; se=[r['se_pf'] for r in d3]
print('d3 exc_pf:', [(r['n'],round(r['e_pf'],5)) for r in d3])
m,e=wmean(x,se); print('d3 const all7: %.5f +- %.5f chi2=%.1f/%d'%(m,e,chi(x,se,m),len(x)-1))
sub=[r for r in d3 if r['n']>=20]
m2,e2=wmean([r['e_pf'] for r in sub],[r['se_pf'] for r in sub])
print('d3 const n>=20 5pts: %.5f +- %.5f chi2=%.1f/%d'%(m2,e2,chi([r['e_pf'] for r in sub],[r['se_pf'] for r in sub],m2),len(sub)-1))
# A/sqrtn weighted LS
num=sum(r['e_pf']/math.sqrt(r['n'])/r['se_pf']**2 for r in d3); den=sum((1/math.sqrt(r['n']))**2/r['se_pf']**2 for r in d3)
A=num/den; c=sum(((r['e_pf']-A/math.sqrt(r['n']))/r['se_pf'])**2 for r in d3)
print('d3 A/sqrtn: A=%.5f chi2=%.1f/%d'%(A,c,len(d3)-1))
print('d4 bounds:', [(r['n'],round(1/(1+r['e_pf']),4)) for r in d4])
print('d3 bounds:', [(r['n'],round(1/(1+r['e_pf']),4)) for r in d3])
print('d4 |cr|/own1:', [(r['n'],round(abs(r['cr'])/r['own1'],3)) for r in d4])
print('d3 |cr|/own1:', [(r['n'],round(abs(r['cr'])/r['own1'],3)) for r in d3])
print('d4 e_pf/e_raw:', [(r['n'],round(r['e_pf']/r['e_raw'],3)) for r in d4])
print('d3 e_pf/e_raw:', [(r['n'],round(r['e_pf']/r['e_raw'],3)) for r in d3])
print('d4 f1:', [(r['n'],round(r['F1'],4)) for r in d4])
print('d3 f1:', [(r['n'],round(r['F1'],4)) for r in d3])
