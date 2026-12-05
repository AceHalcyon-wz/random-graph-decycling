import json, math, sys
sys.stdout.reconfigure(encoding='utf-8')
ext=json.load(open('logs/r1634b_ext.json')); quad=json.load(open('logs/r1634c_quad.json'))
ns=sorted(int(k) for k in ext['T'] if k!='fit')
print('n   G  | cL(T)  cL(T6l) | |B| T vs T6l | rhoE T6l')
for n in ns:
    t=ext['T'][str(n)]; l=ext['T+6l'][str(n)]
    cT=abs(t['A'])/math.sqrt(t['R2r']*t['R2p']); cL=abs(l['A'])/math.sqrt(l['R2r']*l['R2p'])
    print('%2d %5d | %.4f %.4f | %.4f %.4f | %+.3f'%(n,t['G'],cT,cL,abs(t['B']),abs(l['B']),l['rhoE']))
a=ext['T+6l'][str(ns[0])]; b=ext['T+6l'][str(ns[-1])]
cLa=abs(a['A'])/math.sqrt(a['R2r']*a['R2p']); cLb=abs(b['A'])/math.sqrt(b['R2r']*b['R2p'])
tot=math.log((1-a['kappa'])/(1-b['kappa']))
p1=-0.5*math.log(a['R2r']/b['R2r']); p2=-0.5*math.log(a['R2p']/b['R2p']); p3=-math.log(cLa/cLb)
print('ln(1-k) rise %.4f = R2r %.4f (%.0f%%) + R2p %.4f (%.0f%%) + |corrL| %.4f (%.0f%%) + resid %.4f (%.0f%%)'%(
 tot,p1,100*p1/tot,p2,100*p2/tot,p3,100*p3/tot,tot-p1-p2-p3,100*(tot-p1-p2-p3)/tot))
print('--- quad/oof')
for n in ns:
    q=quad[str(n)]
    print('%2d G=%4d lin rho %+.3f |B|=%.4f R2r %.3f R2p %.3f | quad rho %+.3f |B|=%.4f R2r %.3f R2p %.3f | oof lin %+.3f+-%.3f | oof quad %+.3f+-%.3f  kappa %.4f'%(
        n,q['G'],q['lin']['rho'],abs(q['lin']['B']),q['lin']['R2r'],q['lin']['R2p'],
        q['quad']['rho'],abs(q['quad']['B']),q['quad']['R2r'],q['quad']['R2p'],
        q['oof_lin']['rho'],q['oof_lin']['se'],q['oof_quad']['rho'],q['oof_quad']['se'],q['lin']['kappa']))
print('fits:', {k:(round(ext[k]['fit']['exp'],3),round(ext[k]['fit']['se'],3)) for k in ('T','T+6','T+l','T+6l','ALL')})
print('total G',sum(ext['T'][str(n)]['G'] for n in ns))
print('G list',[ext['T'][str(n)]['G'] for n in ns])
