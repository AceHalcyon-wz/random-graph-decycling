# write_r1631.py : insert R1632 rows into the document
import shutil, sys, time
sys.stdout.reconfigure(encoding="utf-8")
DOC = "随机图去环数.md"
txt = open("research/r1632_text.txt", encoding="utf-8").read()
blocks = txt.split("\n@@@\n")
assert len(blocks) == 4, len(blocks)
body, ledger, appendix, append = [b.encode("utf-8") for b in blocks]
for name, t in (("body", body), ("ledger", ledger), ("appendix", appendix), ("append", append)):
    assert b"\n" not in t, "LF inside " + name
    assert b"\r" not in t, "CR inside " + name
assert ledger.count(b"|") == 4, ("ledger pipes", ledger.count(b"|"))
assert appendix.count(b"|") == 4, ("appendix pipes", appendix.count(b"|"))
raw = open(DOC, "rb").read()
cr0 = raw.count(b"\r"); lf0 = raw.count(b"\n")
L = raw.split(b"\n")
print("before: bytes=%d lines=%d CR=%d" % (len(raw), len(L), cr0))
def find(pred, desc):
    hits = [i for i, l in enumerate(L) if pred(l)]
    assert len(hits) == 1, (desc, hits)
    print("  anchor %-10s at 1-based line %d: %s" % (desc, hits[0] + 1, L[hits[0]].decode("utf-8")[:60]))
    return hits[0]
i_body = find(lambda l: l.startswith("**R1631（".encode("utf-8")), "body")
i_led  = find(lambda l: l.startswith("| R1631 | (A4)".encode("utf-8")), "ledger")
i_app  = find(lambda l: l.startswith("| R1631 | 见正文".encode("utf-8")), "appendix")
i_hard = find(lambda l: l.startswith("- **剩余硬步**".encode("utf-8")), "hardstep")
assert i_body < i_led < i_app, (i_body, i_led, i_app)
L[i_hard] = L[i_hard] + append
print("  appended note to line %d (new len %d chars)" % (i_hard + 1, len(L[i_hard].decode('utf-8'))))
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
# post-checks
raw2 = open(DOC, "rb").read()
L2 = raw2.split(b"\n")
print("post: bytes=%d lines=%d CR=%d" % (len(raw2), len(L2), raw2.count(b"\r")))
print("R1632 occurrences:", raw2.count(b"R1632"))
for i,l in enumerate(L2):
    if b"R1632" in l:
        print("  line %d len %d : %s" % (i+1, len(l), l.decode("utf-8")[:80]))
