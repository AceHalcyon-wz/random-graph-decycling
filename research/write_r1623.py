# -*- coding: utf-8 -*-
# write_r1623.py : insert R1623 body / ledger / appendix rows + append note to the 'remaining hard step' line.
import shutil, sys, time
sys.stdout.reconfigure(encoding='utf-8')
DOC = "随机图去环数.md"
txt = open("research/r1623_text.txt", encoding="utf-8").read()
blocks = txt.split("\n@@@\n")
assert len(blocks) == 4, len(blocks)
blocks = [b.replace("@@BT@@", chr(96)) for b in blocks]
body, ledger, appendix, append = [b.encode("utf-8") for b in blocks]
for name, t in (("body", body), ("ledger", ledger), ("appendix", appendix), ("append", append)):
    assert b"\n" not in t, "LF inside " + name
    assert b"\r" not in t, "CR inside " + name

raw = open(DOC, "rb").read()
cr0 = raw.count(b"\r"); lf0 = raw.count(b"\n")
L = raw.split(b"\n")
print("before: bytes=%d lines=%d CR=%d" % (len(raw), len(L), cr0))

def find(pred, desc):
    hits = [i for i, l in enumerate(L) if pred(l)]
    assert len(hits) == 1, (desc, hits)
    print("  anchor %-10s at 1-based line %d: %s" % (desc, hits[0] + 1, L[hits[0]].decode("utf-8")[:60]))
    return hits[0]

i_body = find(lambda l: l.startswith("**R1622（".encode("utf-8")), "body")
i_led  = find(lambda l: l.startswith("| R1622 | (A4)".encode("utf-8")), "ledger")
i_app  = find(lambda l: l.startswith("| R1622 | 见正文".encode("utf-8")), "appendix")
i_hard = find(lambda l: l.startswith("- **剩余硬步**".encode("utf-8")), "hardstep")
assert i_body < i_led < i_app, (i_body, i_led, i_app)

# append note to the remaining-hard-step line (in place, no index shift)
L[i_hard] = L[i_hard] + append
print("  appended note to line %d (new len %d)" % (i_hard + 1, len(L[i_hard])))

# insert new lines after anchors, descending so earlier indices stay valid
ins = sorted([(i_app + 1, appendix), (i_led + 1, ledger), (i_body + 1, body)], key=lambda x: -x[0])
for idx, line in ins:
    L.insert(idx, line)

out = b"\n".join(L)
print("after : bytes=%d lines=%d CR=%d" % (len(out), len(L), out.count(b"\r")))
assert out.count(b"\r") == cr0, "CR count changed"
assert out.count(b"\n") == lf0 + 3, "LF count must grow by 3"
stamp = time.strftime("%Y%m%d_%H%M%S")
bak = "logs/backups/随机图去环数.%s.md" % stamp
shutil.copy2(DOC, bak)
open(DOC, "wb").write(out)
print("backup:", bak)
print("written: %d bytes" % len(out))
