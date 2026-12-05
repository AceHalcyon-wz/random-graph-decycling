import json, math, sys
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))
def row(D,n):
    d=D[n]; s=math.sqrt(max(1-d["R2r"],0)*max(1-d["R2p"],0))
    return d, s
print("set  n   A        B        kappa   | A+B |  s      rhoE")
for st in ("T","T+6l","ALL"):
    D=E[st]
    for n in ("21","30","39","42","45","48","51"):
        if n not in D: continue
        d,s=row(D,n)
        print("%-4s %2s  %+.4f  %+.4f  %.4f  %.4f  %.4f  %+.3f" % (st,n,d["A"],d["B"],d["kappa"],abs(d["A"]+d["B"]),s,d["rhoE"]))
    print()
print("B spread across sets at n=51:", {st: E[st]["51"]["B"] for st in ("T","T+6l","ALL") if "51" in E[st]})
print("\nd=3 (r1629a_geo.json) : B = sqrt((1-R2r)(1-R2p))*rhoE")
G3 = json.load(open("logs/r1629a_geo.json"))
print(type(G3), list(G3)[:6] if isinstance(G3,dict) else len(G3))
