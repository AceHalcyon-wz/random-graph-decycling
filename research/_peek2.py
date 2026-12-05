import io,os
files=["r1533a_bad.py","r1534a_structured.py","r1535a_extended.py","r1535b_base.py","r1536a_support.py","r1536b_base_rules.py","r1537a_basepoly.py","r1537b_multivar.py","r1537c_multivar_stress.py","r1537d_baseformula.py","r1538a_leafdeg2.py"]
for f in files:
    p=os.path.join("research",f)
    t=open(p,encoding="utf-8").read().split("\n")
    print("#### "+f+"  ("+str(len(t))+" lines)")
    print("\n".join(t[:26]))
    print()
