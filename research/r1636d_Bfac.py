import json, math, sys
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))
def tab(setname, label):
    D = E[setname]
    print("\n== %s (%s) : B = s * rhoE, s=sqrt((1-R2r)(1-R2p))" % (label, setname))
    print("  n   R2r    R2p     s       rhoE     B        ln s    ln|rho|  ln|B|")
    prev = None
    for n in sorted([k for k in D if k.isdigit()], key=int):
        d = D[n]
        s = math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0)); rho=d["rhoE"]; B=s*rho
        print("  %2s  %.4f %.4f  %.4f  %+.3f  %+.4f  %+.4f  %+.4f  %+.4f" % (n,d["R2r"],d["R2p"],s,rho,B,
              math.log(s), math.log(abs(rho)) if rho else float('nan'), math.log(abs(B)) if B else float('nan')))
    ns = sorted([k for k in D if k.isdigit()], key=int)
    def get(n,f): return D[n][f]
    n1, n2 = ns[0], ns[-1]
    r1, r2 = get(n1,"R2r"), get(n2,"R2r"); p1, p2 = get(n1,"R2p"), get(n2,"R2p")
    s1 = math.sqrt((1-r1)*(1-p1)); s2 = math.sqrt((1-r2)*(1-p2))
    rho1, rho2 = get(n1,"rhoE"), get(n2,"rhoE")
    print("  delta ln s   = %+.4f  (from %.4f to %.4f)" % (math.log(s2/s1), s1, s2))
    print("  delta ln|rho| = %+.4f  (%.3f to %.3f)" % (math.log(abs(rho2)/abs(rho1)), rho1, rho2))
    print("  delta ln|B|  = %+.4f" % (math.log(abs(s2*rho2)/(abs(s1*rho1)))))
    print("  share of |dln B| from s: %.2f ; from rho: %.2f" % (
        math.log(s2/s1)/(math.log(s2/s1)+math.log(abs(rho2)/abs(rho1))),
        math.log(abs(rho2)/abs(rho1))/(math.log(s2/s1)+math.log(abs(rho2)/abs(rho1)))))
for st,label in (("T+6l","A-block d4"),("T","A-block d4"),("ALL","A-block d4")):
    tab(st,label)
