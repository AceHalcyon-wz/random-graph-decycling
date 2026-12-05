import os,sys
sys.stdout.reconfigure(encoding='utf-8')
files=["r1533a_bad.py","r1534a_structured.py","r1535a_extended.py","r1535b_base.py","r1536a_support.py","r1536b_base_rules.py"]
for f in files:
    p=os.path.join("research",f)
    t=open(p,encoding='utf-8').read().split("\n")
    print("#### "+f)
    print("\n".join(t[:14]))
    print()
