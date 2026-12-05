import os,re
files=["r1533a_bad.py","r1534a_structured.py","r1535a_extended.py","r1535b_base.py","r1536a_support.py","r1536b_base_rules.py","r1537a_basepoly.py","r1537b_multivar.py","r1537c_multivar_stress.py","r1537d_baseformula.py","r1538a_leafdeg2.py"]
for f in files:
    p=os.path.join("research",f)
    raw=open(p,'rb').read()
    try: t=raw.decode('gbk')
    except Exception: t=raw.decode('utf-8',errors='replace')
    lines=t.split("\n")
    doc=[]
    for i,l in enumerate(lines):
        doc.append(l)
        if i>0 and ('"""' in l and l.strip().endswith('"""')): break
        if i>18: break
    print("#### "+f)
    print("\n".join(doc))
    print()
