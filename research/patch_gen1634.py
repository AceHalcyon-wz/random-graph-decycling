import re,sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/gen_r1634.py"
s=open(p,encoding="utf-8").read()
if "n^-0.5" not in s:
    s=s.replace('body=flat(body)','body=flat(body)\nbody=body.replace("$n^-0.5$", r"$n^{-1/2}$")\nassert "$n^-0.5$" not in body and "^-0.5" not in body',1)
    open(p,"w",encoding="utf-8").write(s); print("patched gen")
else: print("already")
