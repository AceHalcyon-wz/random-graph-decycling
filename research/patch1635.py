import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/gen_r1635.py"; s=open(p,encoding="utf-8").read()
s=s.replace('"@RSPREAD@": "%.1f" % rspread','"@RSPREAD@": "%.1f" % abs(rspread)')
s=s.replace('"@NDECL@": "%d" % abs(ndecl)','"@NDECL@": "%d" % round(abs(ndecl))')
s=s.replace('"@A2R@": "%d" % abs(a2ratio)','"@A2R@": "%d" % round(abs(a2ratio))')
s=s.replace('"@EXCR@": "%d" % abs(excratio)','"@EXCR@": "%d" % round(abs(excratio))')
s=s.replace('TBL = "\\n".join(["| $n$','TBL = "\\n".join([r"| $n$')
open(p,"w",encoding="utf-8").write(s); print("ok")
