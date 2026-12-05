import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/r1643a_summary.py"; s=open(p,encoding="utf-8").read()
old='''                R2={k:float(np.mean(R2[k])) for k in R2},
                varT3=float(np.var(T3b,ddof=1)), T3mean=float(np.mean(T3b)))'''
new='''                R2={k:float(np.mean(R2[k])) for k in R2},
                varT3=float(np.var(T3b,ddof=1)), T3mean=float(np.mean(T3b)),
                cross=cross(bases))'''
assert s.count(old)==1
s=s.replace(old,new)
old2='''def within(rows_by_tag):
    B={k:[] for k in ("pf","raw","p")}; R2={k:[] for k in ("pf","raw","p")}; T3b=[]'''
new2='''def cross(bases):
    A=np.array(bases,float)
    X=np.column_stack([np.ones(len(A)),A[:,0],A[:,1],A[:,2]])
    out={}
    for nm,idx in (("pf",3),("raw",4)):
        b,*_=np.linalg.lstsq(X,A[:,idx],rcond=None)
        e=A[:,idx]-X@b
        out[nm]=[float(x) for x in b[1:]]+[float(1-e.var()/A[:,idx].var())]
    return out

def within(rows_by_tag):
    B={k:[] for k in ("pf","raw","p")}; R2={k:[] for k in ("pf","raw","p")}; T3b=[]; bases=[]'''
assert s.count(old2)==1
s=s.replace(old2,new2)
old3='''            T3b.append(float(np.mean([r["T3"] for r in tr])))'''
new3='''            T3b.append(float(np.mean([r["T3"] for r in tr])))
            bases.append([tr[0]["T3"],tr[0]["T4"],tr[0]["lamn"],float(np.log(tr[0]["Xpf"])),float(np.log(tr[0]["Xr"]))])'''
assert s.count(old3)==1
s=s.replace(old3,new3)
old4='''    print("        R2 pf/raw/p %.3f/%.3f/%.3f | varT3 %.4f meanT3 %.3f | add %.1e"%('''
new4='''    print("        cross pf %+.4f(R2 %.3f) raw %+.4f(R2 %.3f)"%(
        r["cross"]["pf"][0],r["cross"]["pf"][-1],r["cross"]["raw"][0],r["cross"]["raw"][-1]))
    print("        R2 pf/raw/p %.3f/%.3f/%.3f | varT3 %.4f meanT3 %.3f | add %.1e"%('''
assert s.count(old4)==1
s=s.replace(old4,new4)
open(p,"w",encoding="utf-8").write(s); print("patched")
