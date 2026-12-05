import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/gen_r1635.py"; s=open(p,encoding="utf-8").read()
s=s.replace('"@FGROW@": "%d" % fgrow','"@FGROW@": "%d" % round(fgrow)')
s=s.replace('"@LAMMIN@": "%d" % (100 * min(LAMINF) // 1)','"@LAMMIN@": "%d" % round(min(LAMINF))')
s=s.replace('"@LAMMAX@": "%d" % (100 * max(LAMINF) // 1 + 1)','"@LAMMAX@": "%d" % round(max(LAMINF))')
open(p,"w",encoding="utf-8").write(s); print("ok")
