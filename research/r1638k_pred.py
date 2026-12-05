import json, math, sys
sys.stdout.reconfigure(encoding="utf-8")
vr=0.1307; vp51=0.0608; q=0.536; kap51=0.0634
SP=1.498   # kappa ~ n^-SP
A_pow=kap51*51**SP
PF=1.425; CF=0.0391
A_fl=(kap51-CF)*51**PF
print("power: kappa(n)=%.3f n^-%.3f  (kappa(51)=%.4f)"%(A_pow,SP,A_pow*51**-SP))
print("floor: kappa(n)=%.4f+%.3f n^-%.3f (kappa(51)=%.4f)"%(CF,A_fl,PF,CF+A_fl*51**-PF))
def exc_of(n,kap):
    vp=vp51*(n/51.0)**q
    sq=(math.sqrt(vr)-math.sqrt(vp))**2
    return 0.9*(sq+2*math.sqrt(vr*vp)*kap), sq, vp
print("\n n | kappa_pow kappa_fl | exc_pow exc_fl | sqrt-gap  vp")
rows=[]
for n in (51,60,80,100,150,200,300,500):
    kp=A_pow*n**-SP; kf=CF+A_fl*n**-PF
    ep=exc_of(n,kp); ef=exc_of(n,kf)
    rows.append((n,kp,kf,ep[0],ef[0],ep[1],ep[2]))
    print("%4d | %.4f %.4f | %.4f %.4f | %.4f %.4f"%(n,kp,kf,ep[0],ef[0],ep[1],ep[2]))
json.dump(dict(A_pow=A_pow,SP=SP,PF=PF,cfloor=CF,A_fl=A_fl,vr=vr,vp51=vp51,q=q,rows=rows), open("logs/r1638k_pred.json","w"))
