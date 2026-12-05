# -*- coding: utf-8 -*-
# patch_r1622note.py : add the missing R1622 note into the §8.5 'remaining hard step' line (bytes only).
import sys, shutil, time
sys.stdout.reconfigure(encoding="utf-8")
DOC = "随机图去环数.md"
note = ("（R1622：饱和线上 pf 族 $=$ 独立集余集（$X_e=I(G,n-k)$，$e(A)=k\\iff e(B)=0$，逐图核验 $0$ 反例），"
        "重叠谱与环长两套精确分解把 $\\sqrt n$ 律归到非对角重叠相关（对角项仅 $1/\\mathbb EX$，$n{=}27$ 时占 $87\\%$）；"
        "团簇机制（$\\ge k-2$ 重叠连通）被否证（$\\mathbb E[C]\\approx1.3$ 近常数，与「$\\propto\\sqrt n$ 个独立单元」不符），"
        "解析靶改写为 $\\mathrm{Corr}\\cdot\\sqrt n\\to C_\\infty\\approx0.31$）")
raw = open(DOC, "rb").read()
cr0 = raw.count(b"\r"); lf0 = raw.count(b"\n")
L = raw.split(b"\n")
s = L[1062].decode("utf-8")
assert s.startswith("- **剩余硬步**"), s[:30]
anchor = "（R1623："
assert s.count(anchor) == 1, s.count(anchor)
assert "（R1622" not in s
s2 = s.replace(anchor, note + anchor)
L[1062] = s2.encode("utf-8")
out = b"\n".join(L)
assert out.count(b"\r") == cr0 and out.count(b"\n") == lf0
assert b"\r" not in s2.encode("utf-8")
ts = time.strftime("%Y%m%d_%H%M%S")
shutil.copy2(DOC, "logs/backups/随机图去环数.%s.md" % ts)
open(DOC, "wb").write(out)
print("patched line 1063: %d -> %d chars; bytes %d -> %d; CR=%d" % (len(s), len(s2), len(raw), len(out), out.count(b"\r")))
print("backup logs/backups/随机图去环数.%s.md" % ts)
