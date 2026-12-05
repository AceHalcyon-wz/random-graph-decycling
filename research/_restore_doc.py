# -*- coding: utf-8 -*-
import io, os, shutil, datetime
cap = r"C:/Users/15272/AppData/Local/Temp/dsh-workspace-changes-QWZUnk/captures/0b3d6bf616ce1b7c9fe2e68d3519fa84fe3d2a05"
doc = "随机图去环数.md"
# 先备份当前（损坏）版本，再从 capture 恢复
ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
bakdir = "logs/backups"
if not os.path.isdir(bakdir): os.makedirs(bakdir)
shutil.copy2(doc, os.path.join(bakdir, "随机图去环数.broken_%s.md" % ts))
s = io.open(cap, encoding="utf-8", newline="").read()
assert s.count("R1541-F") >= 1 and s.count("R1533-A") == 1
L = s.split("\n")
print("restore lines", len(L), "chars", len(s))
# 修正 496-497 的不平衡数学行（合并成一行）
fixed = False
for i in range(len(L) - 1):
    if L[i].rstrip().endswith("\\qquad") and L[i].count("$") % 2 == 1 and L[i+1].lstrip().startswith("\\boxed"):
        L[i] = L[i].rstrip() + " " + L[i+1].lstrip()
        del L[i+1]
        fixed = True
        print("joined at line", i+1)
        break
print("joined?", fixed)
out = "\n".join(L)
io.open(doc, "w", encoding="utf-8", newline="").write(out)
s2 = io.open(doc, encoding="utf-8").read()
L2 = s2.split("\n")
print("final lines", len(L2), "chars", len(s2), "bytes", os.path.getsize(doc))
odd = [i+1 for i in range(480, 545) if L2[i].count("$") % 2 == 1]
print("odd-dollar in 481-545:", odd)
