# -*- coding: utf-8 -*-
import sys, shutil, time
sys.stdout.reconfigure(encoding="utf-8")
DOC = "随机图去环数.md"
raw = open(DOC, "rb").read(); cr0 = raw.count(b"\r"); lf0 = raw.count(b"\n")
L = raw.split(b"\n")
s = L[1120].decode("utf-8")
old = "三个诊断排除「混合链伪影」"
print("count old:", s.count(old))
assert s.count(old) == 1
s2 = s.replace(old, "四个诊断排除「混合链伪影」")
assert "三个诊断" not in s2
L[1120] = s2.encode("utf-8")
out = b"\n".join(L)
assert out.count(b"\r") == cr0 and out.count(b"\n") == lf0
ts = time.strftime("%Y%m%d_%H%M%S")
shutil.copy2(DOC, "logs/backups/随机图去环数.%s.md" % ts)
open(DOC, "wb").write(out)
print("patched; bytes %d -> %d" % (len(raw), len(out)))
